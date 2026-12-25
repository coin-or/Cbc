// Copyright (C) 2002, International Business Machines
// Corporation and others.  All Rights Reserved.
// This code is licensed under the terms of the Eclipse Public License (EPL).

#if defined(_MSC_VER)
// Turn off compiler warning about long names
#pragma warning(disable : 4786)
#endif
#include "CbcConfig.h"

// Limit OpenBLAS threads whenever OpenBLAS is present, without requiring a
// link-time dependency on it.  On POSIX systems (Linux, macOS) we look up
// the symbol via dlsym(RTLD_DEFAULT) on first call: the helper is a no-op
// when the symbol is absent and fires automatically when OpenBLAS is linked
// directly or transitively — regardless of compiler or -DCLP_USE_OPENBLAS.
// On Windows (MSVC and MinGW) we fall back to the compile-time CLP_USE_OPENBLAS guard.
// Also cap OpenMP itself: OpenBLAS on this platform is built with an OpenMP
// threading backend, and SuiteSparse's CHOLMOD/AMD (used for Clp's dense
// Cholesky) parallelizes its own loops directly via OpenMP too, independent
// of any BLAS-level thread count. Calling openblas_set_num_threads() alone
// does not stop those other OpenMP-parallel regions from defaulting to
// nproc threads (OMP_NUM_THREADS is normally unset), so both calls are
// needed to fully avoid oversubscription/non-determinism.
#if !defined(_WIN32)
#include <dlfcn.h>
namespace {
inline void set_openblas_threads(int n)
{
  typedef void (*fn_t)(int);
  static fn_t fn = reinterpret_cast<fn_t>(dlsym(RTLD_DEFAULT, "openblas_set_num_threads"));
  if (fn)
    fn(n);
}
inline void set_omp_threads(int n)
{
  typedef void (*fn_t)(int);
  static fn_t fn = reinterpret_cast<fn_t>(dlsym(RTLD_DEFAULT, "omp_set_num_threads"));
  if (fn)
    fn(n);
}
} // namespace
#elif defined(CLP_USE_OPENBLAS)
extern "C" void openblas_set_num_threads(int num_threads);
inline void set_openblas_threads(int n) { openblas_set_num_threads(n); }
inline void set_omp_threads(int) {}
#endif

#include <string>
#include <algorithm>
#include <vector>
// #define CBC_DEBUG 1
// #define CHECK_CUT_COUNTS
// #define CHECK_NODE
// #define CHECK_NODE_FULL
// #define NODE_LOG
// #define GLOBAL_CUTS_JUST_POINTERS
// #define MORE_DJ_FIXING
// #define HEURISTIC_INFORM
#ifdef CGL_DEBUG_GOMORY
extern int gomory_try;
#endif
#include <cassert>
#include <cfloat>
#include <cmath>
#include <cstdio>
// include Presolve from Clp
#include "ClpDualRowDantzig.hpp"
#include "ClpNode.hpp"
#include "ClpPresolve.hpp"
#include "ClpSimplexPrimal.hpp"
#include "OsiClpSolverInterface.hpp"

#include "CbcClqFixtureDump.hpp"
#include "CbcRootFixtureDump.hpp"
#include "CbcZeroHalfFixtureDump.hpp"
#include "CbcProbingFixtureDump.hpp"
#include "CbcGomoryFixtureDump.hpp"
#include "CbcTwomirFixtureDump.hpp"
#include "CbcMirFixtureDump.hpp"
#include "CbcEventHandler.hpp"

#include "CbcBranchActual.hpp"
#include "CbcBranchDynamic.hpp"
#include "CbcBranchingRanker.hpp"
#include "CbcCountRowCut.hpp"
#include "CbcCutGenerator.hpp"
#include "CbcFathom.hpp"
#include "CbcBoundPropagation.hpp"
#include "CbcFeasibilityBase.hpp"
#include "CbcFullNodeInfo.hpp"
#include "CbcHeuristic.hpp"
#include "CbcHeuristicDive.hpp"
#include "CbcRootHeuristicSchedule.hpp"
#include "CbcHeuristicFPump.hpp"
#include "CbcHeuristicRINS.hpp"
#include "CbcMessage.hpp"
#include "CbcModel.hpp"
#include "CbcCutPoolFilter.hpp"
#include "CbcOutput.hpp"
#include "CbcStatistics.hpp"
#include "CbcStrategy.hpp"
#include "CbcTreeLocal.hpp"
#include "CoinHelperFunctions.hpp"
#include "CoinPackedMatrix.hpp"
#include "CoinWarmStartBasis.hpp"
#include "OsiAuxInfo.hpp"
#include "OsiChooseVariable.hpp"
#include "OsiColCut.hpp"
#include "OsiCuts.hpp"
#include "OsiRowCut.hpp"
#include "OsiRowCutDebugger.hpp"
#include "OsiSolverBranch.hpp"
#include "OsiSolverInterface.hpp"
#ifdef CBC_HAS_NAUTY
#include "CbcSymmetry.hpp"
#endif
// include Probing
#include "CglGomory.hpp"
#include "CglProbing.hpp"
#include "CglTwomir.hpp"
#include "CglZeroHalf.hpp"
// include preprocessing
#include "CglBKClique.hpp"
#include "CglClique.hpp"
#include "CglDuplicateRow.hpp"
#include "CglKnapsackCover.hpp"
#include "CglPreProcess.hpp"
#include "CglStored.hpp"

#include "CoinMpsIO.hpp"
#include "CoinTime.hpp"
#include "CoinMemUsage.hpp"

#include "CbcCompareActual.hpp"
#include "CbcCompareObjective.hpp"
#include "CbcTree.hpp"
// This may be dummy
#include "CbcThread.hpp"
/* Various functions local to CbcModel.cpp */

typedef struct {
  double useCutoff;
  CbcModel *model;
  int switches;
  int iModel;
} rootBundle;
#ifdef CBC_PROBE_10
typedef struct {
  int number10Depth;
  int lastGoodProbe10Depth;
  int numberGoodProbe10Depth;
  int number10DepthChanged;
  int number10ChangedTotal;
  int numberInf10Depth;
  CglProbing *probe10Depth;
} depth10;
#endif
#ifdef CBC_DEBUG_EXTRA
// This really more for tuning than debugging
// It allows developer to play around more
// See CoinSolve.cpp
extern int cbc_int_debug[4];
extern double cbc_dbl_debug[4];
#endif
static void *doRootCbcThread(void *voidInfo);

namespace {

//-------------------------------------------------------------------
// Returns the greatest common denominator of two
// positive integers, a and b, found using Euclid's algorithm
//-------------------------------------------------------------------
static int gcd(int a, int b)
{
  int remainder = -1;
  // make sure a<=b (will always remain so)
  if (a > b) {
    // Swap a and b
    int temp = a;
    a = b;
    b = temp;
  }
  // if zero then gcd is nonzero (zero may occur in rhs of packed)
  if (!a) {
    if (b) {
      return b;
    } else {
      printf("**** gcd given two zeros!!\n");
      abort();
    }
  }
  while (remainder) {
    remainder = b % a;
    b = a;
    a = remainder;
  }
  return b;
}

#ifdef CHECK_NODE_FULL

/*
  Routine to verify that tree linkage is correct. The invariant that is tested
  is

  reference count = (number of actual references) + (number of branches left)

  The routine builds a set of paired arrays, info and count, by traversing the
  tree. Each CbcNodeInfo is recorded in info, and the number of times it is
  referenced (via the parent field) is recorded in count. Then a final check is
  made to see if the numberPointingToThis_ field agrees.
*/

void verifyTreeNodes(const CbcTree *branchingTree, const CbcModel &model)

{
  if (model.getNodeCount() == 661)
    return;
  printf("*** CHECKING tree after %d nodes\n", model.getNodeCount());

  int j;
  int nNodes = branchingTree->size();
#define MAXINFO 1000
  int *count = new int[MAXINFO];
  CbcNodeInfo **info = new CbcNodeInfo *[MAXINFO];
  int nInfo = 0;
  /*
      Collect all CbcNodeInfo objects in info, by starting from each live node
     and traversing back to the root. Nodes in the live set should have
     unexplored branches remaining.

      TODO: The `while (nodeInfo)' loop could be made to break on reaching a
        common ancester (nodeInfo is found in info[k]). Alternatively, the
        check could change to signal an error if nodeInfo is not found above a
        common ancestor.
    */
  for (j = 0; j < nNodes; j++) {
    CbcNode *node = branchingTree->nodePointer(j);
    if (!node)
      continue;
    CbcNodeInfo *nodeInfo = node->nodeInfo();
    int change = node->nodeInfo()->numberBranchesLeft();
    assert(change);
    while (nodeInfo) {
      int k;
      for (k = 0; k < nInfo; k++) {
        if (nodeInfo == info[k])
          break;
      }
      if (k == nInfo) {
        assert(nInfo < MAXINFO);
        nInfo++;
        info[k] = nodeInfo;
        count[k] = 0;
      }
      nodeInfo = nodeInfo->parent();
    }
  }
  /*
      Walk the info array. For each nodeInfo, look up its parent in info and
      increment the corresponding count.
    */
  for (j = 0; j < nInfo; j++) {
    CbcNodeInfo *nodeInfo = info[j];
    nodeInfo = nodeInfo->parent();
    if (nodeInfo) {
      int k;
      for (k = 0; k < nInfo; k++) {
        if (nodeInfo == info[k])
          break;
      }
      assert(k < nInfo);
      count[k]++;
    }
  }
  /*
      Walk the info array one more time and check that the invariant holds. The
      number of references (numberPointingToThis()) should equal the sum of the
      number of actual references (held in count[]) plus the number of potential
      references (unexplored branches, numberBranchesLeft()).
    */
  for (j = 0; j < nInfo; j++) {
    CbcNodeInfo *nodeInfo = info[j];
    if (nodeInfo) {
      int k;
      for (k = 0; k < nInfo; k++)
        if (nodeInfo == info[k])
          break;
      printf("Nodeinfo %x - %d left, %d count\n", nodeInfo,
        nodeInfo->numberBranchesLeft(), nodeInfo->numberPointingToThis());
      assert(nodeInfo->numberPointingToThis() == count[k] + nodeInfo->numberBranchesLeft());
    }
  }

  delete[] count;
  delete[] info;

  return;
}

#endif /* CHECK_NODE_FULL */

#ifdef CHECK_CUT_COUNTS

/*
  Routine to verify that cut reference counts are correct.
*/
void verifyCutCounts(const CbcTree *branchingTree, CbcModel &model)

{
  printf("*** CHECKING cuts after %d nodes\n", model.getNodeCount());

  int j;
  int nNodes = branchingTree->size();

  /*
      cut.tempNumber_ exists for the purpose of doing this verification. Clear
     it in all cuts. We traverse the tree by starting from each live node and
     working back to the root. At each CbcNodeInfo, check for cuts.
    */
  for (j = 0; j < nNodes; j++) {
    CbcNode *node = branchingTree->nodePointer(j);
    CbcNodeInfo *nodeInfo = node->nodeInfo();
    assert(node->nodeInfo()->numberBranchesLeft());
    while (nodeInfo) {
      int k;
      for (k = 0; k < nodeInfo->numberCuts(); k++) {
        CbcCountRowCut *cut = nodeInfo->cuts()[k];
        if (cut)
          cut->tempNumber_ = 0;
      }
      nodeInfo = nodeInfo->parent();
    }
  }
  /*
      Walk the live set again, this time collecting the list of cuts in use at
     each node. addCuts1 will collect the cuts in model.addedCuts_. Take into
     account that when we recreate the basis for a node, we compress out the
     slack cuts.
    */
  for (j = 0; j < nNodes; j++) {
    CoinWarmStartBasis *debugws = model.getEmptyBasis();
    CbcNode *node = branchingTree->nodePointer(j);
    CbcNodeInfo *nodeInfo = node->nodeInfo();
    int change = node->nodeInfo()->numberBranchesLeft();
    printf("Node %d %x (info %x) var %d way %d obj %g", j, node,
      node->nodeInfo(), node->columnNumber(), node->way(),
      node->objectiveValue());

    model.addCuts1(node, debugws);

    int i;
    int numberRowsAtContinuous = model.numberRowsAtContinuous();
    CbcCountRowCut **addedCuts = model.addedCuts();
    for (i = 0; i < model.currentNumberCuts(); i++) {
      CoinWarmStartBasis::Status status = debugws->getArtifStatus(i + numberRowsAtContinuous);
      if (status != CoinWarmStartBasis::basic && addedCuts[i]) {
        addedCuts[i]->tempNumber_ += change;
      }
    }

    while (nodeInfo) {
      nodeInfo = nodeInfo->parent();
      if (nodeInfo)
        printf(" -> %x", nodeInfo);
    }
    printf("\n");
    delete debugws;
  }
  /*
      The moment of truth: We've tallied up the references by direct scan of the
     search tree. Check for agreement with the count in the cut.

      TODO: Rewrite to check and print mismatch only when tempNumber_ == 0?
    */
  for (j = 0; j < nNodes; j++) {
    CbcNode *node = branchingTree->nodePointer(j);
    CbcNodeInfo *nodeInfo = node->nodeInfo();
    while (nodeInfo) {
      int k;
      for (k = 0; k < nodeInfo->numberCuts(); k++) {
        CbcCountRowCut *cut = nodeInfo->cuts()[k];
        if (cut && cut->tempNumber_ >= 0) {
          if (cut->tempNumber_ != cut->numberPointingToThis())
            printf("mismatch %x %d %x %d %d\n", nodeInfo, k, cut,
              cut->tempNumber_, cut->numberPointingToThis());
          else
            printf("   match %x %d %x %d %d\n", nodeInfo, k, cut,
              cut->tempNumber_, cut->numberPointingToThis());
          cut->tempNumber_ = -1;
        }
      }
      nodeInfo = nodeInfo->parent();
    }
  }

  return;
}

#endif /* CHECK_CUT_COUNTS */

#ifdef CHECK_CUT_SIZE

/*
  Routine to verify that cut reference counts are correct.
*/
void verifyCutSize(const CbcTree *branchingTree, CbcModel &model)
{

  int j;
  int nNodes = branchingTree->size();
  int totalCuts = 0;

  /*
      cut.tempNumber_ exists for the purpose of doing this verification. Clear
     it in all cuts. We traverse the tree by starting from each live node and
     working back to the root. At each CbcNodeInfo, check for cuts.
    */
  for (j = 0; j < nNodes; j++) {
    CbcNode *node = branchingTree->nodePointer(j);
    CbcNodeInfo *nodeInfo = node->nodeInfo();
    assert(node->nodeInfo()->numberBranchesLeft());
    while (nodeInfo) {
      totalCuts += nodeInfo->numberCuts();
      nodeInfo = nodeInfo->parent();
    }
  }
  printf("*** CHECKING cuts (size) after %d nodes - %d cuts\n",
    model.getNodeCount(), totalCuts);
  return;
}

#endif /* CHECK_CUT_SIZE */

} // namespace

/* End unnamed namespace for CbcModel.cpp */

void CbcModel::analyzeObjective()
/*
  Try to find a minimum change in the objective function. The first scan
  checks that there are no continuous variables with non-zero coefficients,
  and grabs the largest objective coefficient associated with an unfixed
  integer variable. The second scan attempts to scale up the objective
  coefficients to a point where they are sufficiently close to integer that
  we can pretend they are integer, and calculate a gcd over the coefficients
  of interest. This will be the minimum increment for the scaled coefficients.
  The final action is to scale the increment back for the original coefficients
  and install it, if it's better than the existing value.

  John's note: We could do better than this.

  John's second note - apologies for changing s to z
*/
{
  const double *objective = getObjCoefficients();
  const double *lower = getColLower();
  const double *upper = getColUpper();
  /*
      Scan continuous and integer variables to see if continuous
      are cover or network with integral rhs.
    */
  double continuousMultiplier = 1.0;
  double *coeffMultiplier = nullptr;
  double largestObj = 0.0;
  double smallestObj = COIN_DBL_MAX;
  // Smallest nonzero |objective coefficient| across ANY free variable,
  // integer or continuous -- unlike smallestObj (integer-only, used below
  // for an unrelated priority heuristic), this is tracked specifically so
  // analyzeObjective()'s CbcCutoffIncrement safety net (see near the end of
  // this function) also works for the common pattern of a single
  // *continuous* objective variable (e.g. minimizing a continuous
  // makespan/cost variable, as in many scheduling formulations) with all
  // other variables having zero cost -- smallestObj alone stays at
  // COIN_DBL_MAX ("no info") in that case since it only looks at integer
  // columns, which would otherwise make the safety net wrongly assume the
  // objective can be arbitrarily fine-grained.
  double smallestObjAny = COIN_DBL_MAX;
  {
    const double *rowLower = getRowLower();
    const double *rowUpper = getRowUpper();
    int numberRows = solver_->getNumRows();
    double *rhs = new double[numberRows];
    memset(rhs, 0, numberRows * sizeof(double));
    int iColumn;
    int numberColumns = solver_->getNumCols();
    // Column copy of matrix
    int problemType = -1;
    const double *element = solver_->getMatrixByCol()->getElements();
    const int *row = solver_->getMatrixByCol()->getIndices();
    const CoinBigIndex *columnStart = solver_->getMatrixByCol()->getVectorStarts();
    const int *columnLength = solver_->getMatrixByCol()->getVectorLengths();
    int numberInteger = 0;
    int numberIntegerObj = 0;
    int numberGeneralIntegerObj = 0;
    int64_t numberIntegerWeight = 0;
    int numberContinuousObj = 0;
    double cost = COIN_DBL_MAX;
    for (iColumn = 0; iColumn < numberColumns; iColumn++) {
      if (upper[iColumn] == lower[iColumn]) {
        CoinBigIndex start = columnStart[iColumn];
        CoinBigIndex end = start + columnLength[iColumn];
        for (CoinBigIndex j = start; j < end; j++) {
          int iRow = row[j];
          rhs[iRow] += lower[iColumn] * element[j];
        }
      } else {
        double objValue = objective[iColumn];
        if (solver_->isInteger(iColumn))
          numberInteger++;
        if (objValue) {
          smallestObjAny = std::min(smallestObjAny, fabs(objValue));
          if (!solver_->isInteger(iColumn)) {
            numberContinuousObj++;
          } else {
            largestObj = std::max(largestObj, fabs(objValue));
            smallestObj = std::min(smallestObj, fabs(objValue));
            numberIntegerObj++;
            if (cost == COIN_DBL_MAX)
              cost = objValue;
            else if (cost != objValue)
              cost = -COIN_DBL_MAX;
            int64_t gap = static_cast< int64_t >(upper[iColumn] - lower[iColumn]);
            if (gap > 1) {
              numberGeneralIntegerObj++;
              numberIntegerWeight += gap;
            }
          }
        }
      }
    }
    {
      // check all equal before we started playing around
      int iPriority = -1;
      for (int i = 0; i < numberObjects_; i++) {
        int k = object_[i]->priority();
        if (iPriority == -1)
          iPriority = k;
        else if (iPriority != k)
          iPriority = -2;
      }
      if (iPriority >= 0)
        moreSpecialOptions2_ |= 2097152;
    }
#ifdef CBC_HAS_NAUTY
    // #define ORBITAL_PRIORITY 0
#ifdef ORBITAL_PRIORITY
    if (symmetryInfo_ || rootSymmetryInfo_) {
      if ((moreSpecialOptions2_ & 2097152) != 0) {
        CbcSymmetry *info = symmetryInfo_ ? symmetryInfo_ : rootSymmetryInfo_;
        int numberColumns = solver_->getNumCols();
        int numberPermutations = info->numberPermutations();
        int *marked = new int[numberColumns];
        memset(marked, 0, numberColumns * sizeof(int));
        if (symmetryInfo_) {
          const int *orbit = info->whichOrbit();
          for (int iColumn = 0; iColumn < numberColumns; iColumn++) {
            if (orbit[iColumn] >= 0)
              marked[iColumn]++;
          }
        } else {
          for (int iPerm = 0; iPerm < numberPermutations; iPerm++) {
            const int *orbit = info->permutation(iPerm);
            for (int iColumn = 0; iColumn < numberColumns; iColumn++) {
              if (orbit[iColumn] >= 0)
                marked[iColumn]++;
            }
          }
          // add in summary permutation
          cbc_permute permutation;
          permutation.orbits = CoinCopyOfArray(marked, numberColumns);
          ;
          permutation.numberPerms = 0;
          // 1 all priorities equal, 2 not
          permutation.numberInPerm = ((moreSpecialOptions2_ & 2097152) != 0) ? 1 : 2;
          info->addPermutation(permutation);
          // switch off changes
          memset(marked, 0, numberColumns * sizeof(int));
        }
        int nChanged = 0;
        for (int i = 0; i < numberObjects_; i++) {
          CbcSimpleInteger *thisOne = dynamic_cast< CbcSimpleInteger * >(object_[i]);
          object_[i]->setPriority(1000);
          if (thisOne) {
            int iColumn = thisOne->columnNumber();
            if (marked[iColumn]) {
              nChanged++;
            }
          }
        }
        if (nChanged) {
          char general[100];
          if (nChanged * 3 > numberObjects_) {
            sprintf(general,
              "%d variables given higher priority for symmetry reasons",
              nChanged);
            const double *columnUpper = solver_->getColUpper();
            for (int i = 0; i < numberObjects_; i++) {
              CbcSimpleInteger *thisOne = dynamic_cast< CbcSimpleInteger * >(object_[i]);
              object_[i]->setPriority(1000);
              if (thisOne) {
                int iColumn = thisOne->columnNumber();
                if (marked[iColumn]) {
                  /*
                    1 or 3 0-1 higher
                    2 or 3 more marked higher
                   */
                  int newPriority = 999;
#if ORBITAL_PRIORITY == 1 || ORBITAL_PRIORITY == 3
                  if (columnUpper[iColumn] == 1.0)
                    newPriority -= 100;
#endif
#if ORBITAL_PRIORITY > 1
                  newPriority -= marked[iColumn];
#endif
                  thisOne->setPriority(newPriority);
                }
              }
            }
          } else {
            sprintf(general,
              "%d variables out of %d could be given higher priority for symmetry reasons",
              nChanged, numberObjects_);
          }
          messageHandler()->message(CBC_GENERAL, messages())
            << general << CoinMessageEol;
        }
        delete[] marked;
      } else if (rootSymmetryInfo_) {
        CbcSymmetry *info = rootSymmetryInfo_;
        int numberColumns = solver_->getNumCols();
        int numberPermutations = info->numberPermutations();
        int *marked = new int[numberColumns];
        memset(marked, 0, numberColumns * sizeof(int));
        for (int iPerm = 0; iPerm < numberPermutations; iPerm++) {
          const int *orbit = info->permutation(iPerm);
          for (int iColumn = 0; iColumn < numberColumns; iColumn++) {
            if (orbit[iColumn] >= 0)
              marked[iColumn]++;
          }
        }
        // add in summary permutation
        cbc_permute permutation;
        permutation.orbits = marked;
        permutation.numberPerms = 0;
        // 1 all priorities equal, 2 not
        permutation.numberInPerm = ((moreSpecialOptions2_ & 2097152) != 0) ? 1 : 2;
        info->addPermutation(permutation);
      }
    }
#else
    if (rootSymmetryInfo_) {
      CbcSymmetry *info = rootSymmetryInfo_;
      int numberColumns = solver_->getNumCols();
      int numberPermutations = info->numberPermutations();
      int *marked = new int[numberColumns];
      memset(marked, 0, numberColumns * sizeof(int));
      for (int iPerm = 0; iPerm < numberPermutations; iPerm++) {
        const int *orbit = info->permutation(iPerm);
        for (int iColumn = 0; iColumn < numberColumns; iColumn++) {
          if (orbit[iColumn] >= 0)
            marked[iColumn]++;
        }
      }
      // add in summary permutation
      cbc_permute permutation;
      permutation.orbits = marked;
      permutation.numberPerms = 0;
      permutation.numberInPerm = 1;
      info->addPermutation(permutation);
    }
#endif
#endif
    int iType = 0;
    if (!numberContinuousObj && numberIntegerObj <= 5 && numberIntegerWeight <= 100 && numberIntegerObj * 3 < numberObjects_ && !parentModel_ && solver_->getNumRows() > 100)
      iType = 1 + 4 + (((moreSpecialOptions_ & 536870912) == 0) ? 2 : 0);
    else if (!numberContinuousObj && numberIntegerObj <= 100 && numberIntegerObj * 5 < numberObjects_ && numberIntegerWeight <= 100 && !parentModel_ && solver_->getNumRows() > 100 && cost != -COIN_DBL_MAX)
      iType = 4 + (((moreSpecialOptions_ & 536870912) == 0) ? 2 : 0);
    else if (!numberContinuousObj && numberIntegerObj <= 100 && numberIntegerObj * 5 < numberObjects_ && !parentModel_ && solver_->getNumRows() > 100 && cost != -COIN_DBL_MAX)
      iType = 8;
    int iTest = getMaximumNodes();
    if (iTest >= 987654320 && iTest < 987654330 && numberObjects_ && !parentModel_) {
      iType = iTest - 987654320;
      printf("Testing %d integer variables out of %d objects (%d integer) have "
             "cost of %g - %d continuous\n",
        numberIntegerObj, numberObjects_, numberInteger, cost,
        numberContinuousObj);
      if (iType == 9)
        exit(77);
      if (numberContinuousObj)
        iType = 0;
    }

    // if (!numberContinuousObj&&(numberIntegerObj<=5||cost!=-COIN_DBL_MAX)&&
    // numberIntegerObj*3<numberObjects_&&!parentModel_&&solver_->getNumRows()>100)
    // {
    if (iType) {
      /*
            A) put high priority on (if none)
            B) create artificial objective (if clp)
            */
      int iPriority = -1;
      for (int i = 0; i < numberObjects_; i++) {
        int k = object_[i]->priority();
        if (iPriority == -1)
          iPriority = k;
        else if (iPriority != k)
          iPriority = -2;
      }
      bool branchOnSatisfied = ((iType & 1) != 0);
      bool createFake = ((iType & 2) != 0);
      bool randomCost = ((iType & 4) != 0);
      if (iPriority >= 0) {
        char general[200];
        if (cost == -COIN_DBL_MAX) {
          sprintf(general,
            "%d integer variables out of %d objects (%d integer) have "
            "costs - high priority",
            numberIntegerObj, numberObjects_, numberInteger);
        } else if (cost == COIN_DBL_MAX) {
          sprintf(
            general,
            "No integer variables out of %d objects (%d integer) have costs",
            numberObjects_, numberInteger);
          branchOnSatisfied = false;
        } else {
          sprintf(general,
            "%d integer variables out of %d objects (%d integer) have "
            "cost of %g - high priority",
            numberIntegerObj, numberObjects_, numberInteger, cost);
        }
        messageHandler()->message(CBC_GENERAL, messages())
          << general << CoinMessageEol;
        sprintf(
          general,
          "branch on satisfied %c create fake objective %c random cost %c",
          branchOnSatisfied ? 'Y' : 'N', createFake ? 'Y' : 'N',
          randomCost ? 'Y' : 'N');
        messageHandler()->message(CBC_GENERAL, messages())
          << general << CoinMessageEol;
        // switch off clp type branching
        // no ? fastNodeDepth_ = -1;
        int highPriority = (branchOnSatisfied) ? -999 : 100;
        for (int i = 0; i < numberObjects_; i++) {
          CbcSimpleInteger *thisOne = dynamic_cast< CbcSimpleInteger * >(object_[i]);
          object_[i]->setPriority(1000);
          if (thisOne) {
            int iColumn = thisOne->columnNumber();
            if (objective[iColumn])
              thisOne->setPriority(highPriority);
          }
        }
      }
      OsiClpSolverInterface *clpSolver = dynamic_cast< OsiClpSolverInterface * >(solver_);
      if (clpSolver && createFake) {
        // Create artificial objective to be used when all else fixed
        int numberColumns = clpSolver->getNumCols();
        double *fakeObj = new double[numberColumns];
        // Column copy
        const CoinPackedMatrix *matrixByCol = clpSolver->getMatrixByCol();
        // const double * element = matrixByCol.getElements();
        // const int * row = matrixByCol.getIndices();
        // const CoinBigIndex * columnStart = matrixByCol.getVectorStarts();
        const int *columnLength = matrixByCol->getVectorLengths();
        const double *solution = clpSolver->getColSolution();
        /*
                  Generate a random objective function for problems where the
           given objective function is not terribly useful. (Nearly feasible,
           single integer variable, that sort of thing.
                */
        CoinDrand48(true, 1234567);
        for (int i = 0; i < numberColumns; i++) {
          double lowerValue = lower[i];
          double upperValue = upper[i];
          double value = (randomCost) ? ceil((CoinDrand48() + 0.5) * 1000)
                                      : i + 1 + columnLength[i] * 1000;
          value *= 0.001;
          // value += columnLength[i];
          if (lowerValue > -1.0e5 || upperValue < 1.0e5) {
            if (fabs(lowerValue) > fabs(upperValue))
              value = -value;
            if (clpSolver->isInteger(i)) {
              double solValue = solution[i];
              // Better to add in 0.5 or 1.0??
              if (solValue < lowerValue + 1.0e-6)
                value = fabs(value) + 0.5; // fabs(value*1.5);
              else if (solValue > upperValue - 1.0e-6)
                value = -fabs(value) - 0.5; //-fabs(value*1.5);
            }
          } else {
            value = 0.0;
          }
          fakeObj[i] = value;
        }
        // pass to solver
        clpSolver->setFakeObjective(fakeObj);
        delete[] fakeObj;
      }
    } else if (largestObj < smallestObj * 5.0 && !parentModel_ && !numberContinuousObj && !numberGeneralIntegerObj && numberIntegerObj * 2 < std::min(numberColumns, 20)) {
      // up priorities on costed
      int iPriority = -1;
      for (int i = 0; i < numberObjects_; i++) {
        int k = object_[i]->priority();
        if (iPriority == -1)
          iPriority = k;
        else if (iPriority != k)
          iPriority = -2;
      }
      if (iPriority >= 100) {
#if CBC_USEFUL_PRINTING > 1
        printf("Setting variables with obj to high priority\n");
#endif
        for (int i = 0; i < numberObjects_; i++) {
          CbcSimpleInteger *obj = dynamic_cast< CbcSimpleInteger * >(object_[i]);
          if (obj) {
            int iColumn = obj->columnNumber();
            if (objective[iColumn])
              object_[i]->setPriority(iPriority - 1);
          }
        }
      }
    }
    int iRow;
    for (iRow = 0; iRow < numberRows; iRow++) {
      if (rowLower[iRow] > -1.0e20 && fabs(rowLower[iRow] - rhs[iRow] - floor(rowLower[iRow] - rhs[iRow] + 0.5)) > 1.0e-10) {
        continuousMultiplier = 0.0;
        break;
      }
      if (rowUpper[iRow] < 1.0e20 && fabs(rowUpper[iRow] - rhs[iRow] - floor(rowUpper[iRow] - rhs[iRow] + 0.5)) > 1.0e-10) {
        continuousMultiplier = 0.0;
        break;
      }
      // set rhs to limiting value
      if (rowLower[iRow] != rowUpper[iRow]) {
        if (rowLower[iRow] > -1.0e20) {
          if (rowUpper[iRow] < 1.0e20) {
            // no good
            continuousMultiplier = 0.0;
            break;
          } else {
            rhs[iRow] = rowLower[iRow] - rhs[iRow];
            if (problemType < 0)
              problemType = 3; // set cover
            else if (problemType != 3)
              problemType = 4;
          }
        } else {
          rhs[iRow] = rowUpper[iRow] - rhs[iRow];
          if (problemType < 0)
            problemType = 1; // set partitioning <=
          else if (problemType != 1)
            problemType = 4;
        }
      } else {
        rhs[iRow] = rowUpper[iRow] - rhs[iRow];
        if (problemType < 0)
          problemType = 3; // set partitioning ==
        else if (problemType != 2)
          problemType = 2;
      }
      if (fabs(rhs[iRow] - 1.0) > 1.0e-12)
        problemType = 4;
    }
    if (continuousMultiplier) {
      // 1 network, 2 cover, 4 negative cover
      int possible = 7;
      bool unitRhs = true;
      // See which rows could be set cover
      for (iColumn = 0; iColumn < numberColumns; iColumn++) {
        if (upper[iColumn] > lower[iColumn] + 1.0e-8) {
          CoinBigIndex start = columnStart[iColumn];
          CoinBigIndex end = start + columnLength[iColumn];
          for (CoinBigIndex j = start; j < end; j++) {
            double value = element[j];
            if (value == 1.0) {
            } else if (value == -1.0) {
              rhs[row[j]] = -0.5;
            } else {
              rhs[row[j]] = -COIN_DBL_MAX;
            }
          }
        }
      }
      for (iColumn = 0; iColumn < numberColumns; iColumn++) {
        if (upper[iColumn] > lower[iColumn] + 1.0e-8) {
          if (!isInteger(iColumn)) {
            CoinBigIndex start = columnStart[iColumn];
            CoinBigIndex end = start + columnLength[iColumn];
            double rhsValue = 0.0;
            // 1 all ones, -1 all -1s, 2 all +- 1, 3 no good
            int type = 0;
            for (CoinBigIndex j = start; j < end; j++) {
              double value = element[j];
              if (fabs(value) != 1.0) {
                type = 3;
                break;
              } else if (value == 1.0) {
                if (!type)
                  type = 1;
                else if (type != 1)
                  type = 2;
              } else {
                if (!type)
                  type = -1;
                else if (type != -1)
                  type = 2;
              }
              int iRow = row[j];
              if (rhs[iRow] == -COIN_DBL_MAX) {
                type = 3;
                break;
              } else if (rhs[iRow] == -0.5) {
                // different values
                unitRhs = false;
              } else if (rhsValue) {
                if (rhsValue != rhs[iRow])
                  unitRhs = false;
              } else {
                rhsValue = rhs[iRow];
              }
            }
            // if no elements OK
            if (type == 3) {
              // no good
              possible = 0;
              break;
            } else if (type == 2) {
              if (end - start > 2) {
                // no good
                possible = 0;
                break;
              } else {
                // only network
                possible &= 1;
                if (!possible)
                  break;
              }
            } else if (type == 1) {
              // only cover
              possible &= 2;
              if (!possible)
                break;
            } else if (type == -1) {
              // only negative cover
              possible &= 4;
              if (!possible)
                break;
            }
          }
        }
      }
      if ((possible == 2 || possible == 4) && !unitRhs) {
#if COIN_DEVELOP > 1
        printf("XXXXXX Continuous all +1 but different rhs\n");
#endif
        possible = 0;
      }
      // may be all integer
      if (possible != 7) {
        if (!possible)
          continuousMultiplier = 0.0;
        else if (possible == 1)
          continuousMultiplier = 1.0;
        else
          continuousMultiplier = 0.0; // 0.5 was incorrect;
#if COIN_DEVELOP > 1
        if (continuousMultiplier)
          printf("XXXXXX multiplier of %g\n", continuousMultiplier);
#endif
        if (continuousMultiplier == 0.5) {
          coeffMultiplier = new double[numberColumns];
          bool allOne = true;
          for (iColumn = 0; iColumn < numberColumns; iColumn++) {
            coeffMultiplier[iColumn] = 1.0;
            if (upper[iColumn] > lower[iColumn] + 1.0e-8) {
              if (!isInteger(iColumn)) {
                CoinBigIndex start = columnStart[iColumn];
                int iRow = row[start];
                double value = rhs[iRow];
                assert(value >= 0.0);
                if (value != 0.0 && value != 1.0)
                  allOne = false;
                coeffMultiplier[iColumn] = 0.5 * value;
              }
            }
          }
          if (allOne) {
            // back to old way
            delete[] coeffMultiplier;
            coeffMultiplier = nullptr;
          }
        }
      } else {
        // all integer
        problemType_ = problemType;
#if COIN_DEVELOP > 1
        printf("Problem type is %d\n", problemType_);
#endif
      }
    }

    // But try again
    if (continuousMultiplier < 1.0) {
      memset(rhs, 0, numberRows * sizeof(double));
      int *count = new int[numberRows];
      memset(count, 0, numberRows * sizeof(int));
      for (iColumn = 0; iColumn < numberColumns; iColumn++) {
        CoinBigIndex start = columnStart[iColumn];
        CoinBigIndex end = start + columnLength[iColumn];
        if (upper[iColumn] == lower[iColumn]) {
          for (CoinBigIndex j = start; j < end; j++) {
            int iRow = row[j];
            rhs[iRow] += lower[iColumn] * element[j];
          }
        } else if (solver_->isInteger(iColumn)) {
          for (CoinBigIndex j = start; j < end; j++) {
            int iRow = row[j];
            if (fabs(element[j] - floor(element[j] + 0.5)) > 1.0e-10)
              rhs[iRow] = COIN_DBL_MAX;
          }
        } else {
          for (CoinBigIndex j = start; j < end; j++) {
            int iRow = row[j];
            count[iRow]++;
            if (fabs(element[j]) != 1.0)
              rhs[iRow] = COIN_DBL_MAX;
          }
        }
      }
      // now look at continuous
      bool allGood = true;
      double direction = solver_->getObjSenseInCbc();
#if COIN_DEVELOP > 1
      int numberObj = 0;
#endif
      for (iColumn = 0; iColumn < numberColumns; iColumn++) {
        if (upper[iColumn] > lower[iColumn]) {
          double objValue = objective[iColumn] * direction;
          if (objValue && !solver_->isInteger(iColumn)) {
#if COIN_DEVELOP > 1
            numberObj++;
#endif
            CoinBigIndex start = columnStart[iColumn];
            CoinBigIndex end = start + columnLength[iColumn];
            if (objValue > 0.0) {
              // wants to be as low as possible
              if (lower[iColumn] < -1.0e10 || fabs(lower[iColumn] - floor(lower[iColumn] + 0.5)) > 1.0e-10) {
                allGood = false;
                break;
              } else if (upper[iColumn] < 1.0e10 && fabs(upper[iColumn] - floor(upper[iColumn] + 0.5)) > 1.0e-10) {
                allGood = false;
                break;
              }
              bool singletonRow = true;
              bool equality = false;
              for (CoinBigIndex j = start; j < end; j++) {
                int iRow = row[j];
                if (count[iRow] > 1)
                  singletonRow = false;
                else if (rowLower[iRow] == rowUpper[iRow])
                  equality = true;
                double rhsValue = rhs[iRow];
                double lowerValue = rowLower[iRow];
                double upperValue = rowUpper[iRow];
                if (rhsValue < 1.0e20) {
                  if (lowerValue > -1.0e20)
                    lowerValue -= rhsValue;
                  if (upperValue < 1.0e20)
                    upperValue -= rhsValue;
                }
                if (fabs(rhsValue) > 1.0e20 || fabs(rhsValue - floor(rhsValue + 0.5)) > 1.0e-10 || fabs(element[j]) != 1.0) {
                  // no good
                  allGood = false;
                  break;
                }
                if (element[j] > 0.0) {
                  if (lowerValue > -1.0e20 && fabs(lowerValue - floor(lowerValue + 0.5)) > 1.0e-10) {
                    // no good
                    allGood = false;
                    break;
                  }
                } else {
                  if (upperValue < 1.0e20 && fabs(upperValue - floor(upperValue + 0.5)) > 1.0e-10) {
                    // no good
                    allGood = false;
                    break;
                  }
                }
              }
              if (!singletonRow && end > start + 1 && !equality)
                allGood = false;
              if (!allGood)
                break;
            } else {
              // wants to be as high as possible
              if (upper[iColumn] > 1.0e10 || fabs(upper[iColumn] - floor(upper[iColumn] + 0.5)) > 1.0e-10) {
                allGood = false;
                break;
              } else if (lower[iColumn] > -1.0e10 && fabs(lower[iColumn] - floor(lower[iColumn] + 0.5)) > 1.0e-10) {
                allGood = false;
                break;
              }
              bool singletonRow = true;
              bool equality = false;
              for (CoinBigIndex j = start; j < end; j++) {
                int iRow = row[j];
                if (count[iRow] > 1)
                  singletonRow = false;
                else if (rowLower[iRow] == rowUpper[iRow])
                  equality = true;
                double rhsValue = rhs[iRow];
                double lowerValue = rowLower[iRow];
                double upperValue = rowUpper[iRow];
                if (rhsValue < 1.0e20) {
                  if (lowerValue > -1.0e20)
                    lowerValue -= rhsValue;
                  if (upperValue < 1.0e20)
                    upperValue -= rhsValue;
                }
                if (fabs(rhsValue) > 1.0e20 || fabs(rhsValue - floor(rhsValue + 0.5)) > 1.0e-10 || fabs(element[j]) != 1.0) {
                  // no good
                  allGood = false;
                  break;
                }
                if (element[j] < 0.0) {
                  if (lowerValue > -1.0e20 && fabs(lowerValue - floor(lowerValue + 0.5)) > 1.0e-10) {
                    // no good
                    allGood = false;
                    break;
                  }
                } else {
                  if (upperValue < 1.0e20 && fabs(upperValue - floor(upperValue + 0.5)) > 1.0e-10) {
                    // no good
                    allGood = false;
                    break;
                  }
                }
              }
              if (!singletonRow && end > start + 1 && !equality)
                allGood = false;
              if (!allGood)
                break;
            }
          }
        }
      }
      delete[] count;
      if (allGood) {
#if COIN_DEVELOP > 1
        if (numberObj)
          printf(
            "YYYY analysis says all continuous with costs will be integer\n");
#endif
        continuousMultiplier = 1.0;
      }
    }
    delete[] rhs;
  }
  /*
      Take a first scan to see if there are unfixed continuous variables in the
      objective.  If so, the minimum objective change could be arbitrarily
     small. Also pick off the maximum coefficient of an unfixed integer
     variable.

      If the objective is found to contain only integer variables, set the
      fathoming discipline to strict.
    */
  double maximumCost = 0.0;
  // double trueIncrement=0.0;
  int iColumn;
  int numberColumns = getNumCols();
  double scaleFactor = 1.0; // due to rhs etc
  /*
      Original model did not have integer bounds.
    */
  if ((specialOptions_ & 65536) == 0) {
    /* be on safe side (later look carefully as may be able to
           to get 0.5 say if bounds are multiples of 0.5 */
    for (iColumn = 0; iColumn < numberColumns; iColumn++) {
      if (upper[iColumn] > lower[iColumn] + 1.0e-8) {
        double value;
        value = fabs(lower[iColumn]);
        if (floor(value + 0.5) != value) {
          scaleFactor = std::min(scaleFactor, 0.5);
          if (floor(2.0 * value + 0.5) != 2.0 * value) {
            scaleFactor = std::min(scaleFactor, 0.25);
            if (floor(4.0 * value + 0.5) != 4.0 * value) {
              scaleFactor = 0.0;
            }
          }
        }
        value = fabs(upper[iColumn]);
        if (floor(value + 0.5) != value) {
          scaleFactor = std::min(scaleFactor, 0.5);
          if (floor(2.0 * value + 0.5) != 2.0 * value) {
            scaleFactor = std::min(scaleFactor, 0.25);
            if (floor(4.0 * value + 0.5) != 4.0 * value) {
              scaleFactor = 0.0;
            }
          }
        }
      }
    }
  }
  bool possibleMultiple = continuousMultiplier != 0.0 && scaleFactor != 0.0;
  if (possibleMultiple) {
    for (iColumn = 0; iColumn < numberColumns; iColumn++) {
      if (upper[iColumn] > lower[iColumn] + 1.0e-8) {
        maximumCost = std::max(maximumCost, fabs(objective[iColumn]));
      }
    }
  }
  setIntParam(CbcModel::CbcFathomDiscipline, possibleMultiple);
  /*
      If a nontrivial increment is possible, try and figure it out. We're
     looking for gcd(c<j>) for all c<j> that are coefficients of unfixed integer
      variables. Since the c<j> might not be integers, try and inflate them
      sufficiently that they look like integers (and we'll deflate the gcd
      later).

      2520.0 is used as it is a nice multiple of 2,3,5,7
    */
  bool certifiedIncrementFound = false;
  if (possibleMultiple && maximumCost) {
    int increment = 0;
    double multiplier = 2520.0;
    while (10.0 * multiplier * maximumCost < 1.0e8)
      multiplier *= 10.0;
    int bigIntegers = 0; // Count of large costs which are integer
    for (iColumn = 0; iColumn < numberColumns; iColumn++) {
      if (upper[iColumn] > lower[iColumn] + 1.0e-8) {
        double objValue = fabs(objective[iColumn]);
        if (!isInteger(iColumn)) {
          if (!coeffMultiplier)
            objValue *= continuousMultiplier;
          else
            objValue *= coeffMultiplier[iColumn];
        }
        if (objValue) {
          double value = objValue * multiplier;
          if (value < 2.1e9) {
            int nearest = static_cast< int >(floor(value + 0.5));
            if (fabs(value - floor(value + 0.5)) > 1.0e-8) {
              increment = 0;
              break;
            } else if (!increment) {
              increment = nearest;
            } else {
              increment = gcd(increment, nearest);
            }
          } else {
            // large value - may still be multiple of 1.0
            if (fabs(objValue - floor(objValue + 0.5)) > 1.0e-8) {
              increment = 0;
              break;
            } else {
              bigIntegers++;
            }
          }
        }
      }
    }
    if (coeffMultiplier) {
      delete[] coeffMultiplier;
      coeffMultiplier = nullptr;
    }
    /*
          If the increment beats the current value for objective change, install
       it.
        */
    if (increment) {
      double value = increment;
      double cutoff = getDblParam(CbcModel::CbcCutoffIncrement);
      if (bigIntegers) {
        // allow for 1.0
        increment = gcd(increment, static_cast< int >(multiplier));
        value = increment;
      }
      value /= multiplier;
      value *= scaleFactor;
      // trueIncrement=std::max(cutoff,value);;
      if (value * 0.999 > cutoff) {
        if ((moreSpecialOptions2_ & 65536) == 0) {
          messageHandler()->message(CBC_INTEGERINCREMENT, messages())
            << value << CoinMessageEol;
          setDblParam(CbcModel::CbcCutoffIncrement,
            std::max(value * 0.999, value - 1.0e-4));
          certifiedIncrementFound = true;
        } else {
          // lazy constraints - can't be certain
          char temp[100];
          sprintf(temp, "May be able to increase cutoff increment to %g - but we have lazy constraints", std::max(value * 0.999, value - 1.0e-4));
          messageHandler()->message(CBC_GENERAL, messages())
            << temp << CoinMessageEol;
        }
      } else if ((moreSpecialOptions2_ & 65536) == 0) {
        // The GCD scan DID succeed here (increment != 0) and certifies
        // that no two feasible integer objective values can differ by less
        // than "value" -- but the already-installed cutoff is at least as
        // large as that certified value. If cutoff is *larger* than what
        // we could actually certify (e.g. it's still the unproven 1e-4
        // constructor default, and this instance's true certified
        // increment is smaller, as on s250r10 where fine-grained ~5e-05
        // objective coefficients only certify a much smaller gap), using
        // the larger, uncertified cutoff as a pruning bound is unsafe: it
        // can fathom a subtree containing a genuinely better solution.
        // Bring it down to the certified value in that case.
        if (value * 1.001 < cutoff)
          setDblParam(CbcModel::CbcCutoffIncrement, value);
        certifiedIncrementFound = true;
      }
    }
  }

  if (!certifiedIncrementFound) {
    /* We were unable to certify, via the GCD-of-scaled-objective-
       coefficients analysis above, that any particular positive value is a
       safe lower bound on the difference between two distinct feasible
       integer objective values (e.g. because the model has continuous
       variables with a nonzero objective, or its integer objective
       coefficients don't scale to near-integers within tolerance -- both
       common with "real-valued" costs such as distances/times, which can
       have coefficients far finer than 1e-4, e.g. 5e-05). In that case the
       *unproven* CbcCutoffIncrement default installed by the constructor
       (1e-4) must not be allowed to stand, since applying it as a pruning
       cutoff (bestObjective_ - increment) can fathom a subtree containing a
       strictly better feasible solution whose true improvement is smaller
       than this unverified assumption -- this is exactly what happened on
       MIPLIB's s250r10 instance (true optimum ~8.5e-05 better than the
       falsely "proven optimal" incumbent Cbc reported, entirely because of
       this uncertified 1e-4 default).

       Clamping straight to 0 whenever no GCD-certified value is available
       is the maximally safe choice, but a full mip-sanity-data regression
       run showed it costs real pruning power on plenty of instances where
       the uncertified 1e-4 was, in practice, still a fine assumption (27
       gap regressions, 11 instances losing a within-budget "proven
       optimal" close, vs. only 11 instances improving). Use
       smallestObjAny -- the smallest |objective coefficient| among ANY
       free variable (integer or continuous) with a nonzero objective
       coefficient -- as a much less blunt (though still not perfectly
       rigorous, since simultaneous multi-variable changes could in
       principle cancel to something smaller) fallback bound instead of an
       unconditional 0: no single-variable perturbation can change the
       objective by less than smallestObjAny, so capping the increment
       there specifically targets instances like s250r10 (smallestObjAny
       ~5e-05, well below the uncertified 1e-4 default) while leaving the
       default's pruning power intact for the much more common case of
       coarser-grained objectives (smallestObjAny >= 1e-4) -- including
       the frequent single-continuous-objective-variable pattern (e.g.
       minimizing a continuous makespan/cost variable with coefficient 1.0,
       common in scheduling formulations), where it was never actually in
       danger. */
    double safeIncrement = (smallestObjAny < COIN_DBL_MAX) ? smallestObjAny : 0.0;
    if (safeIncrement < getDblParam(CbcModel::CbcCutoffIncrement)
      && getDblParam(CbcModel::CbcCutoffIncrement) == 1.0e-4)
      setDblParam(CbcModel::CbcCutoffIncrement, safeIncrement);
  }

  if (coeffMultiplier)
    delete[] coeffMultiplier;

  return;
}

/*
saveModel called (carved out of) BranchandBound
*/
void CbcModel::saveModel(OsiSolverInterface *saveSolver,
  double *checkCutoffForRestart, bool *feasible)
{
  if (saveSolver && (specialOptions_ & 32768) != 0) {
    // See if worth trying reduction
    *checkCutoffForRestart = getCutoff();
    bool tryNewSearch = solverCharacteristics_->reducedCostsAccurate()
      /*&& (*checkCutoffForRestart < 1.0e20)*/;
    int numberColumns = getNumCols();
    if (tryNewSearch) {
#if CBC_USEFUL_PRINTING > 1
      printf("after %d nodes, cutoff %g - looking\n", numberNodes_,
        getCutoff());
#endif
      saveSolver->resolve();
      double direction = saveSolver->getObjSenseInCbc();
      double gap = *checkCutoffForRestart - saveSolver->getObjValue() * direction;
      double tolerance;
      saveSolver->getDblParam(OsiDualTolerance, tolerance);
      if (gap <= 0.0)
        gap = tolerance;
      gap += 100.0 * tolerance;
      double integerTolerance = getDblParam(CbcIntegerTolerance);

      const double *lower = saveSolver->getColLower();
      const double *upper = saveSolver->getColUpper();
      const double *solution = saveSolver->getColSolution();
      const double *reducedCost = saveSolver->getReducedCost();

#ifdef CBC_HAS_NAUTY
#define CBC_HAS_NAUTY2
#endif
#ifdef CBC_HAS_NAUTY2
      double *saveLower = nullptr;
      double *saveUpper = nullptr;
      if (rootSymmetryInfo_ && (moreSpecialOptions2_ & 131072) != 0) {
        if (true) { // try both ways
          saveLower = CoinCopyOfArray(solver_->getColLower(), numberColumns);
          saveUpper = CoinCopyOfArray(solver_->getColUpper(), numberColumns);
        } else {
          saveLower = CoinCopyOfArray(continuousSolver_->getColLower(), numberColumns);
          saveUpper = CoinCopyOfArray(continuousSolver_->getColUpper(), numberColumns);
        }
      }
#endif
      int numberFixed = 0;
      int numberFixed2 = 0;
      for (int i = 0; i < numberIntegers_; i++) {
        int iColumn = integerVariable_[i];
        double djValue = direction * reducedCost[iColumn];
        if (upper[iColumn] - lower[iColumn] > integerTolerance) {
          if (solution[iColumn] < lower[iColumn] + integerTolerance && djValue > gap) {
            saveSolver->setColUpper(iColumn, lower[iColumn]);
            numberFixed++;
          } else if (solution[iColumn] > upper[iColumn] - integerTolerance && -djValue > gap) {
            saveSolver->setColLower(iColumn, upper[iColumn]);
            numberFixed++;
          }
        } else {
          numberFixed2++;
        }
      }
#ifdef COIN_DEVELOP
      /*
              We're debugging. (specialOptions 1)
            */
      if ((specialOptions_ & 1) != 0) {
        const OsiRowCutDebugger *debugger = saveSolver->getRowCutDebugger();
        if (debugger) {
          printf("Contains optimal\n");
          OsiSolverInterface *temp = saveSolver->clone();
          const double *solution = debugger->optimalSolution();
          const double *lower = temp->getColLower();
          const double *upper = temp->getColUpper();
          int n = temp->getNumCols();
          for (int i = 0; i < n; i++) {
            if (temp->isInteger(i)) {
              double value = floor(solution[i] + 0.5);
              assert(value >= lower[i] && value <= upper[i]);
              temp->setColLower(i, value);
              temp->setColUpper(i, value);
            }
          }
          temp->writeMps("reduced_fix");
          delete temp;
          saveSolver->writeMps("reduced");
        } else {
          abort();
        }
      }
      printf("Restart could fix %d integers (%d already fixed)\n",
        numberFixed + numberFixed2, numberFixed2);
#endif
#ifdef CBC_HAS_NAUTY2
      if (rootSymmetryInfo_ && (moreSpecialOptions2_ & 131072) != 0) {
        // better to sort changed for least interaction?
        if (numberFixed + numberFixed2) {
          int nExtra = 0;
          for (int iColumn = 0; iColumn < numberColumns; iColumn++) {
            if (!upper[iColumn] && saveUpper[iColumn])
              nExtra += rootSymmetryInfo_->changeBounds(
                iColumn, saveLower, saveUpper, saveSolver, 0);
          }
          if (nExtra) {
            // printf("TIGHTEN2 orbital %d bounds\n",nExtra);
            rootSymmetryInfo_->fixSuccess(nExtra);
          }
        }
        delete[] saveLower;
        delete[] saveUpper;
      }
#endif
      // #define CBC_RESTART_MULTIPLIER 999
#if CBC_RESTART_MULTIPLIER
      char general[100];
      sprintf(general,
        "Restart could fix %d integers out of %d (%d already fixed)",
        numberFixed + numberFixed2, numberIntegers_, numberFixed2);
      messageHandler()->message(CBC_GENERAL, messages())
        << general << CoinMessageEol;
      numberFixed += numberFixed2;
      if (numberFixed * CBC_RESTART_MULTIPLIER < numberColumns)
        tryNewSearch = false;
#else
      numberFixed += numberFixed2;
      // DETERMINISTIC_TUNING think harder
      if (numberNodes_) {
        // if (!numberFixed)
        if (numberFixed * 20 < numberColumns)
          tryNewSearch = false;
      } else {
        if (numberFixed * 20 < numberColumns) //	if (!numberFixed)
          tryNewSearch = false;
      }
#endif
    }
    // check for odd cuts
    {
      int iGenerator;
      for (iGenerator = 0; iGenerator < numberCutGenerators_; iGenerator++) {
        CglCutGenerator *generator = generator_[iGenerator]->generator();

        if (generator->needsOriginalModel())
          break;
      }
      if (iGenerator < numberCutGenerators_)
        tryNewSearch = false;
    }
    if (tryNewSearch) {
      // back to solver without cuts?
      OsiSolverInterface *solver2 = continuousSolver_->clone();
      const double *lower = saveSolver->getColLower();
      const double *upper = saveSolver->getColUpper();
      for (int i = 0; i < numberIntegers_; i++) {
        int iColumn = integerVariable_[i];
        solver2->setColLower(iColumn, lower[iColumn]);
        solver2->setColUpper(iColumn, upper[iColumn]);
      }
      // swap
      double *newSolution = new double[numberColumns];
      double objectiveValue = *checkCutoffForRestart;
      CbcSerendipity heuristic(*this);
      if (bestSolution_)
        heuristic.setInputSolution(bestSolution_, bestObjective_);
      if ((specialOptions_ & 512) != 0)
        heuristic.setFractionSmall(100.0);
      heuristic.setFeasibilityPumpOptions(1008013);
      // Use numberNodes to say how many are original rows
      heuristic.setNumberNodes(continuousSolver_->getNumRows());
#ifdef COIN_DEVELOP
      if (continuousSolver_->getNumRows() < solver2->getNumRows())
        printf("%d rows added ZZZZZ\n",
          solver_->getNumRows() - continuousSolver_->getNumRows());
#endif
      double subBestPossible = -COIN_DBL_MAX;
      int returnCode = heuristic.smallBranchAndBound(
        solver2, -1, newSolution, objectiveValue, *checkCutoffForRestart,
        "Reduce", &subBestPossible);
      delete solver2;
      if (returnCode < 0) {
#ifdef COIN_DEVELOP
        printf("Restart - not small enough to do search after fixing\n");
#endif
        delete[] newSolution;
      } else {
        if ((returnCode & 1) != 0) {
          // increment number of solutions so other heuristics can test
          numberSolutions_++;
          numberHeuristicSolutions_++;
          lastHeuristic_ = nullptr;
          setBestSolution(CBC_ROUNDING, objectiveValue, newSolution);
        }
        delete[] newSolution;
        useRestartBound(subBestPossible, (returnCode & 2) != 0);
        *feasible = false; // stop search
      }
    }
  }
}
/*
  The restart searches all solutions better than the cutoff, so its bound is
  a bound for the whole problem. If it finished with the bound below the
  cutoff, it stopped on the gap tolerance: record that, or the end of
  branchAndBound takes the incumbent as the bound and reports the solution as
  proven optimal, with a gap of 0. If it stopped on a limit (nodes, time),
  which the main model also sees as its own, only the bound is taken over.
*/
void CbcModel::useRestartBound(double restartBestPossible, bool restartFinished)
{
  if (restartBestPossible > -COIN_DBL_MAX && restartBestPossible < getCutoff()) {
    bestPossibleObjective_ = std::min(std::max(bestPossibleObjective_, restartBestPossible),
      bestObjective_);
    if (restartFinished)
      stoppedOnGap_ = true;
  }
}
/*
Adds integers, called from BranchandBound()
*/
void CbcModel::AddIntegers()
{
  int numberColumns = continuousSolver_->getNumCols();
  int numberRows = continuousSolver_->getNumRows();
  int numberOriginalIntegers = numberIntegers_;
  int *del = new int[std::max(numberColumns, numberRows)];
  int *original = new int[numberColumns];
  char *possibleRow = new char[numberRows];
  {
    const CoinPackedMatrix *rowCopy = continuousSolver_->getMatrixByRow();
    const int *column = rowCopy->getIndices();
    const int *rowLength = rowCopy->getVectorLengths();
    const CoinBigIndex *rowStart = rowCopy->getVectorStarts();
    const double *rowLower = continuousSolver_->getRowLower();
    const double *rowUpper = continuousSolver_->getRowUpper();
    const double *element = rowCopy->getElements();
    for (int i = 0; i < numberRows; i++) {
      int nLeft = 0;
      bool possible = false;
      if (rowLower[i] < -1.0e20) {
        double value = rowUpper[i];
        if (fabs(value - floor(value + 0.5)) < 1.0e-8)
          possible = true;
      } else if (rowUpper[i] > 1.0e20) {
        double value = rowLower[i];
        if (fabs(value - floor(value + 0.5)) < 1.0e-8)
          possible = true;
      } else {
        double value = rowUpper[i];
        if (rowLower[i] == rowUpper[i] && fabs(value - floor(value + 0.5)) < 1.0e-8)
          possible = true;
      }
      double allSame = (possible) ? 0.0 : -1.0;
      for (CoinBigIndex j = rowStart[i]; j < rowStart[i] + rowLength[i]; j++) {
        int iColumn = column[j];
        if (continuousSolver_->isInteger(iColumn)) {
          if (fabs(element[j]) != 1.0)
            possible = false;
        } else {
          nLeft++;
          if (!allSame) {
            allSame = fabs(element[j]);
          } else if (allSame > 0.0) {
            if (allSame != fabs(element[j]))
              allSame = -1.0;
          }
        }
      }
      if (nLeft == rowLength[i] && allSame > 0.0)
        possibleRow[i] = 2;
      else if (possible || !nLeft)
        possibleRow[i] = 1;
      else
        possibleRow[i] = 0;
    }
  }
  int nDel = 0;
  for (int i = 0; i < numberColumns; i++) {
    original[i] = i;
    if (continuousSolver_->isInteger(i))
      del[nDel++] = i;
  }
  {
    // we must not exclude current best solution (rounding errors)
    // also not if large values
    const int *row = continuousSolver_->getMatrixByCol()->getIndices();
    const CoinBigIndex *columnStart = continuousSolver_->getMatrixByCol()->getVectorStarts();
    const int *columnLength = continuousSolver_->getMatrixByCol()->getVectorLengths();
    const double *solution = continuousSolver_->getColSolution();
    for (int iColumn = 0; iColumn < numberColumns; iColumn++) {
      if (!continuousSolver_->isInteger(iColumn)) {
        double value = bestSolution_ ? bestSolution_[iColumn] : 0.0;
        double value2 = solution[iColumn];
        if (fabs(value - floor(value + 0.5)) > 1.0e-8 || fabs(value2) > 1.0e3) {
          CoinBigIndex start = columnStart[iColumn];
          CoinBigIndex end = start + columnLength[iColumn];
          for (CoinBigIndex j = start; j < end; j++) {
            int iRow = row[j];
            possibleRow[iRow] = 0;
          }
        }
      }
    }
  }
  int nExtra = 0;
  OsiSolverInterface *copy1 = continuousSolver_->clone();
  int nPass = 0;
  while (nDel && nPass < 10) {
    nPass++;
    OsiSolverInterface *copy2 = copy1->clone();
    int nLeft = 0;
    for (int i = 0; i < nDel; i++)
      original[del[i]] = -1;
    for (int i = 0; i < numberColumns; i++) {
      int kOrig = original[i];
      if (kOrig >= 0)
        original[nLeft++] = kOrig;
    }
    assert(nLeft == numberColumns - nDel);
    copy2->deleteCols(nDel, del);
    numberColumns = copy2->getNumCols();
    const CoinPackedMatrix *rowCopy = copy2->getMatrixByRow();
    numberRows = rowCopy->getNumRows();
    const int *column = rowCopy->getIndices();
    const int *rowLength = rowCopy->getVectorLengths();
    const CoinBigIndex *rowStart = rowCopy->getVectorStarts();
    const double *rowLower = copy2->getRowLower();
    const double *rowUpper = copy2->getRowUpper();
    const double *element = rowCopy->getElements();
    const CoinPackedMatrix *columnCopy = copy2->getMatrixByCol();
    const int *columnLength = columnCopy->getVectorLengths();
    nDel = 0;
    // Could do gcd stuff on ones with costs
    for (int i = 0; i < numberRows; i++) {
      if (!rowLength[i]) {
        del[nDel++] = i;
      } else if (possibleRow[i]) {
        if (rowLength[i] == 1) {
          CoinBigIndex k = rowStart[i];
          int iColumn = column[k];
          if (!copy2->isInteger(iColumn)) {
            double mult = 1.0 / fabs(element[k]);
            if (rowLower[i] < -1.0e20) {
              // treat rhs as multiple of 1 unless elements all same
              double value = ((possibleRow[i] == 2) ? rowUpper[i] : 1.0) * mult;
              if (fabs(value - floor(value + 0.5)) < 1.0e-8) {
                del[nDel++] = i;
                if (columnLength[iColumn] == 1) {
                  copy2->setInteger(iColumn);
                  int kOrig = original[iColumn];
                  setOptionalInteger(kOrig);
                }
              }
            } else if (rowUpper[i] > 1.0e20) {
              // treat rhs as multiple of 1 unless elements all same
              double value = ((possibleRow[i] == 2) ? rowLower[i] : 1.0) * mult;
              if (fabs(value - floor(value + 0.5)) < 1.0e-8) {
                del[nDel++] = i;
                if (columnLength[iColumn] == 1) {
                  copy2->setInteger(iColumn);
                  int kOrig = original[iColumn];
                  setOptionalInteger(kOrig);
                }
              }
            } else {
              // treat rhs as multiple of 1 unless elements all same
              double value = ((possibleRow[i] == 2) ? rowUpper[i] : 1.0) * mult;
              if (rowLower[i] == rowUpper[i] && fabs(value - floor(value + 0.5)) < 1.0e-8) {
                del[nDel++] = i;
                copy2->setInteger(iColumn);
                int kOrig = original[iColumn];
                setOptionalInteger(kOrig);
              }
            }
          }
        } else {
          // only if all singletons
          bool possible = false;
          if (rowLower[i] < -1.0e20) {
            double value = rowUpper[i];
            if (fabs(value - floor(value + 0.5)) < 1.0e-8)
              possible = true;
          } else if (rowUpper[i] > 1.0e20) {
            double value = rowLower[i];
            if (fabs(value - floor(value + 0.5)) < 1.0e-8)
              possible = true;
          } else {
            double value = rowUpper[i];
            if (rowLower[i] == rowUpper[i] && fabs(value - floor(value + 0.5)) < 1.0e-8)
              possible = true;
          }
          if (possible) {
            for (CoinBigIndex j = rowStart[i]; j < rowStart[i] + rowLength[i];
              j++) {
              int iColumn = column[j];
              if (columnLength[iColumn] != 1 || fabs(element[j]) != 1.0) {
                possible = false;
                break;
              }
            }
            if (possible) {
              for (CoinBigIndex j = rowStart[i]; j < rowStart[i] + rowLength[i];
                j++) {
                int iColumn = column[j];
                if (!copy2->isInteger(iColumn)) {
                  copy2->setInteger(iColumn);
                  int kOrig = original[iColumn];
                  setOptionalInteger(kOrig);
                }
              }
              del[nDel++] = i;
            }
          }
        }
      }
    }
    if (nDel) {
      copy2->deleteRows(nDel, del);
      // pack down possible
      int n = 0;
      for (int i = 0; i < nDel; i++)
        possibleRow[del[i]] = -1;
      for (int i = 0; i < numberRows; i++) {
        if (possibleRow[i] >= 0)
          possibleRow[n++] = possibleRow[i];
      }
    }
    if (nDel != numberRows) {
      nDel = 0;
      for (int i = 0; i < numberColumns; i++) {
        if (copy2->isInteger(i)) {
          del[nDel++] = i;
          nExtra++;
        }
      }
    } else {
      nDel = 0;
    }
    delete copy1;
    copy1 = copy2->clone();
    delete copy2;
  }
  // See if what's left is a network
  bool couldBeNetwork = false;
  if (copy1->getNumRows() && copy1->getNumCols()) {
    OsiClpSolverInterface *clpSolver = dynamic_cast< OsiClpSolverInterface * >(copy1);
    if (false && clpSolver) {
      numberRows = clpSolver->getNumRows();
      char *rotate = new char[numberRows];
      int n = clpSolver->getModelPtr()->findNetwork(rotate, 1.0);
      delete[] rotate;
#if CBC_USEFUL_PRINTING > 1
      printf("INTA network %d rows out of %d\n", n, numberRows);
#endif
      if (std::abs(n) == numberRows) {
        couldBeNetwork = true;
        for (int i = 0; i < numberRows; i++) {
          if (!possibleRow[i]) {
            couldBeNetwork = false;
#if CBC_USEFUL_PRINTING > 1
            printf("but row %d is bad\n", i);
#endif
            break;
          }
        }
      }
    } else {
      numberColumns = copy1->getNumCols();
      numberRows = copy1->getNumRows();
      const double *rowLower = copy1->getRowLower();
      const double *rowUpper = copy1->getRowUpper();
      couldBeNetwork = true;
      for (int i = 0; i < numberRows; i++) {
        if (rowLower[i] > -1.0e20 && fabs(rowLower[i] - floor(rowLower[i] + 0.5)) > 1.0e-12) {
          couldBeNetwork = false;
          break;
        }
        if (rowUpper[i] < 1.0e20 && fabs(rowUpper[i] - floor(rowUpper[i] + 0.5)) > 1.0e-12) {
          couldBeNetwork = false;
          break;
        }
        if (possibleRow[i] == 0) {
          couldBeNetwork = false;
          break;
        }
      }
      if (couldBeNetwork) {
        const CoinPackedMatrix *matrixByCol = copy1->getMatrixByCol();
        const double *element = matrixByCol->getElements();
        // const int * row = matrixByCol->getIndices();
        const CoinBigIndex *columnStart = matrixByCol->getVectorStarts();
        const int *columnLength = matrixByCol->getVectorLengths();
        for (int iColumn = 0; iColumn < numberColumns; iColumn++) {
          CoinBigIndex start = columnStart[iColumn];
          CoinBigIndex end = start + columnLength[iColumn];
          if (end > start + 2) {
            couldBeNetwork = false;
            break;
          }
          int type = 0;
          for (CoinBigIndex j = start; j < end; j++) {
            double value = element[j];
            if (fabs(value) != 1.0) {
              couldBeNetwork = false;
              break;
            } else if (value == 1.0) {
              if ((type & 1) == 0)
                type |= 1;
              else
                type = 7;
            } else if (value == -1.0) {
              if ((type & 2) == 0)
                type |= 2;
              else
                type = 7;
            }
          }
          if (type > 3) {
            couldBeNetwork = false;
            break;
          }
        }
      }
    }
  }
  if (couldBeNetwork) {
    for (int i = 0; i < numberColumns; i++)
      setOptionalInteger(original[i]);
  }
  if (nExtra || couldBeNetwork) {
    numberColumns = copy1->getNumCols();
    numberRows = copy1->getNumRows();
    if (!numberColumns || !numberRows) {
      int numberColumns = solver_->getNumCols();
      for (int i = 0; i < numberColumns; i++)
        assert(solver_->isInteger(i));
    }
#if CBC_USEFUL_PRINTING > 1
    if (couldBeNetwork || nExtra)
      printf("INTA %d extra integers, %d left%s\n", nExtra, numberColumns,
        couldBeNetwork ? ", all network" : "");
#endif
    findIntegers(true, 2);
    convertToDynamic();
  }
#if CBC_USEFUL_PRINTING > 1
  if (!couldBeNetwork && copy1->getNumCols() && copy1->getNumRows()) {
    printf("INTA %d rows and %d columns remain\n", copy1->getNumRows(),
      copy1->getNumCols());
    if (copy1->getNumCols() < 200) {
      copy1->writeMps("moreint");
      printf("INTA Written remainder to moreint.mps.gz %d rows %d cols\n",
        copy1->getNumRows(), copy1->getNumCols());
    }
  }
#endif
  delete copy1;
  delete[] del;
  delete[] original;
  delete[] possibleRow;
  // double check increment
  analyzeObjective();
  // If any changes - tell code
  if (numberOriginalIntegers < numberIntegers_)
    synchronizeModel();
}
/**
  \todo
  Normally, it looks like we enter here from command dispatch in the main
  routine, after calling the solver for an initial solution
  (CbcModel::initialSolve, which simply calls the solver's initialSolve
  routine.) The first thing we do is call resolve. Presumably there are
  circumstances where this is nontrivial? There's also a call from
  CbcModel::originalModel (tied up with integer presolve), which should be
  checked.

*/

#ifdef CONFLICT_CUTS
// #define PRINT_CONFLICT 1
#if PRINT_CONFLICT == 1
static int numberConflictCuts = 0;
static int lastNumberConflictCuts = 0;
static double lengthConflictCuts = 0.0;
#endif
#endif
/*
  The overall flow can be divided into three stages:
    * Prep: Check that the lp relaxation remains feasible at the root. If so,
      do all the setup for B&C.
    * Process the root node: Generate cuts, apply heuristics, and in general do
      the best we can to resolve the problem without B&C.
    * Do B&C search until we hit a limit or exhaust the search tree.

  Keep in mind that in general there is no node in the search tree that
  corresponds to the active subproblem. The active subproblem is represented
  by the current state of the model,  of the solver, and of the constraint
  system held by the solver.
*/
#if defined(CBC_HAS_OSICPX) && defined(CBC_HAS_CPLEX)
#include "OsiCpxSolverInterface.hpp"
#include "cplex.h"
#endif
#ifdef GET_ALL_SOLUTIONS
int nget_All_solutions;
int maxget_All_solutions;
int maxget_All_values;
int get_All_master = 9999;
int *get_All_starts = nullptr;
int *get_All_rows = nullptr;
double *get_All_values = nullptr;
double *get_All_objs = nullptr;
static double *get_All_rand = nullptr;
static double *get_All_rand2 = nullptr;
double *get_All_trueobj = nullptr;
// debug
int *get_All_trueseq;
#endif
// Forward declaration -- defined (with full rationale) just above
// CbcModel::resolve(); detects a resolve cut short by the remaining-time
// deadline (Clp status==3, secondaryStatus==9) as opposed to a genuine
// proven infeasibility, so callers don't misreport "infeasible" for what
// was really just running out of time.
static bool resolveHitTimeLimit(const OsiSolverInterface *solver);
// True when the solver's objective value is not a bound because the time
// limit stopped the LP before it was solved (timeUp is
// maximumSecondsReached()). getObjValue() then belongs to whatever point the
// LP had reached, often its starting point, and can lie above the optimum.
static bool lpStoppedOnTimeLimit(const OsiSolverInterface *solver, bool timeUp)
{
  return !solver->isProvenOptimal() && !solver->isProvenPrimalInfeasible()
    && !solver->isProvenDualInfeasible()
    && (timeUp || resolveHitTimeLimit(solver));
}
void CbcModel::branchAndBound(int doStatistics)

{
#ifdef GET_ALL_SOLUTIONS
  if (dblParam_[CbcCutoffIncrement] == -3333.0) {
    numberHeuristics_ = 0;
    numberCutGenerators_ = 0;
    numberStrong_ = 0;
    numberBeforeTrust_ = 0;
    // dblParam_[CbcCutoffIncrement]=-1.0e10;
    nget_All_solutions = 0;
    maxget_All_solutions = 50;
    maxget_All_values = 1000;
    delete[] get_All_starts;
    delete[] get_All_objs;
    delete[] get_All_rows;
    delete[] get_All_values;
    get_All_starts = new int[maxget_All_solutions + 1];
    get_All_starts[0] = 0;
    get_All_objs = new double[maxget_All_solutions];
    get_All_rand2 = new double[maxget_All_solutions];
    get_All_rows = new int[maxget_All_values];
    get_All_values = new double[maxget_All_values];
    get_All_rand = new double[get_All_master];
    for (int i = 0; i < get_All_master; i++)
      get_All_rand[i] = drand48();
  }
#endif
#ifdef CBC_PROBE_10
  if ((specialOptions_ & 2048) == 0) {
    depth10 *info10 = reinterpret_cast< depth10 * >(depth10Probing_);
    if (info10) {
      delete info10->probe10Depth;
      delete info10;
      depth10Probing_ = nullptr;
    }
    CglProbing *tempProbing = nullptr;
    for (int i = 0; i < numberCutGenerators_; i++) {
      if (dynamic_cast< CglProbing * >(generator_[i]->generator())) {
        tempProbing = dynamic_cast< CglProbing * >(generator_[i]->generator());
        break;
      }
    }
    // Could do when parallel - think later
    if (tempProbing && numberThreads_ < 2) {
      info10 = new depth10;
      memset(info10, 0, sizeof(depth10));
      depth10Probing_ = info10;
      CglProbing *probe10Depth = new CglProbing(*tempProbing);
      // look at these
      probe10Depth->setUsingObjective(true);
      probe10Depth->setMaxPass(1);
      probe10Depth->setMaxPassRoot(0);
      probe10Depth->setMaxLook(100);
      // -3: do both row-cut types at root; in tree, column-bound fixes only.
      // Using +3 allows in-tree row strengthening cuts derived from
      // locally-tightened (node-local) bounds, which can cut off the
      // global optimal solution.
      probe10Depth->setRowCuts(-3);
      probe10Depth->setMaxElements(300);
      info10->probe10Depth = probe10Depth;
      // probe10Depth->setMaxProbeRoot(solver_->getNumCols());
      //  Mark variables to be tightened
      // void tightenThese(const OsiSolverInterface & solver, int number, const int * which);
    }
  }
#endif
  // randomNumberGenerator_.setSeed(987654321);
  if (!parentModel_) {
#if !defined(_WIN32)
    // make sure openblas and any OpenMP-parallel library (e.g. CHOLMOD) only use one thread
    set_openblas_threads(1);
    set_omp_threads(1);
#endif
    /*
        Capture a time stamp before we start (unless set).
    */
    if (!dblParam_[CbcStartSeconds]) {
      if (!useElapsedTime())
        dblParam_[CbcStartSeconds] = CoinCpuTime();
      else
        dblParam_[CbcStartSeconds] = CoinGetTimeOfDay();
    }
  }
  dblParam_[CbcSmallestChange] = COIN_DBL_MAX;
  dblParam_[CbcSumChange] = 0.0;
  dblParam_[CbcLargestChange] = 0.0;
  intParam_[CbcNumberBranches] = 0;
  double lastBestPossibleObjective = -COIN_DBL_MAX;
  // when to check for restart
  int nextCheckRestart = 50;
  // Force minimization !!!!
  bool flipObjective = (solver_->getObjSense() < 0.0);
  if (flipObjective) {
    // In solver_ cutoff is correct with sign reversed
    double cutoff;
    solver_->getDblParam(OsiDualObjectiveLimit, cutoff);
    // treat as if minimize
    assert(fabs(dblParam_[CbcCurrentCutoff]) == fabs(cutoff) || fabs(cutoff) > 1.0e40);
    dblParam_[CbcCurrentCutoff] = -cutoff;
    flipModel();
  }
  dblParam_[CbcOptimizationDirection] = 1.0; // was solver_->getObjSense();
  strongInfo_[0] = 0;
  strongInfo_[1] = 0;
  strongInfo_[2] = 0;
  strongInfo_[3] = 0;
  strongInfo_[4] = 0;
  strongInfo_[5] = 0;
  strongInfo_[6] = 0;
  numberStrongIterations_ = 0;
  currentNode_ = nullptr;
  // See if should do cuts old way
  if (parallelMode() < 0) {
    specialOptions_ |= 4096 + 8192;
  } else if (parallelMode() > 0) {
    specialOptions_ |= 4096;
  }
  int saveMoreSpecialOptions = moreSpecialOptions_;
  if (dynamic_cast< CbcTreeLocal * >(tree_))
    specialOptions_ |= 4096 + 8192;
  if (numberThreads_ && (dynamic_cast< CbcTreeLocal * >(tree_) || dynamic_cast< CbcTreeVariable * >(tree_))) {
    /* Local tree search takes an empty node list to mean that the current
       neighbourhood has been searched, and then reverses the local branching
       cut or stops. With threads the list is empty whenever the threads hold
       all the open nodes, so the search ended early and reported wrong optima
       (#520). Search without threads. */
    handler_->message(CBC_GENERAL, messages_)
      << "Local tree search does not work with threads - searching without threads"
      << CoinMessageEol;
    numberThreads_ = 0;
  }
  {
    OsiClpSolverInterface *clpSolver = dynamic_cast< OsiClpSolverInterface * >(solver_);
    if (clpSolver) {
      // pass in disaster handler
      CbcDisasterHandler handler(this);
      clpSolver->passInDisasterHandler(&handler);
      // Initialise solvers seed (unless users says not)
      if ((specialOptions_ & 4194304) == 0) 
        clpSolver->getModelPtr()->setRandomSeed(solverRandomSeed_);
#if CLP_START_FINISH == 0
      if ((moreSpecialOptions2_ & 8388608) != 0) // no crunch
#endif 
        clpSolver->setSpecialOptions(clpSolver->specialOptions() | 2048);
      // switch off max time in solver
      clpSolver->getModelPtr()->setMaximumSeconds(-1.0);
      clpSolver->getModelPtr()->setMaximumWallSeconds(-1.0);
    }
  }
  // original solver (only set if pre-processing)
  OsiSolverInterface *originalSolver = nullptr;
  int numberOriginalObjects = numberObjects_;
  OsiObject **originalObject = nullptr;
  // Save whether there were any objects
  // Set up strategies
  /*
      See if the user has supplied a strategy object and deal with it if
     present. The call to setupOther will set numberStrong_ and
     numberBeforeTrust_, and perform integer preprocessing, if requested.

      We need to hang on to a pointer to solver_. setupOther will assign a
      preprocessed solver to model, but will instruct assignSolver not to trash
     the existing one.
    */
  if (strategy_) {
    // May do preprocessing
    originalSolver = solver_;
    strategy_->setupOther(*this);
    if (strategy_->preProcessState()) {
      // pre-processing done
      if (strategy_->preProcessState() < 0) {
        // infeasible (or unbounded)
        status_ = 0;
        if (!solver_->isProvenDualInfeasible()) {
          handler_->message(CBC_INFEAS, messages_) << CoinMessageEol;
          secondaryStatus_ = 1;
        } else {
          handler_->message(CBC_UNBOUNDED, messages_) << CoinMessageEol;
          secondaryStatus_ = 7;
        }
        originalContinuousObjective_ = COIN_DBL_MAX;
        if (flipObjective)
          flipModel();
        return;
      } else if (numberObjects_ && object_) {
        numberOriginalObjects = numberObjects_;
        // redo sequence
        numberIntegers_ = 0;
        int numberColumns = getNumCols();
        int nOrig = originalSolver->getNumCols();
        CglPreProcess *process = strategy_->process();
        assert(process);
        const int *originalColumns = process->originalColumns();
        // allow for cliques etc
        nOrig = std::max(nOrig, originalColumns[numberColumns - 1] + 1);
#ifdef CHECK_KNOWN_SOLUTION
        // try and redo debugger
        OsiRowCutDebugger *debugger = const_cast< OsiRowCutDebugger * >(solver_->getRowCutDebuggerAlways());
        if (debugger) {
          if (numberColumns <= debugger->numberColumns())
            debugger->redoSolution(numberColumns, originalColumns);
          else
            debugger = nullptr; // no idea how to handle (SOS?)
        }
#endif
        // User-provided solution might have been best. Synchronise.
        if (bestSolution_) {
          // need to redo - in case no better found in BAB
          // just get integer part right
          for (int i = 0; i < numberColumns; i++) {
            int jColumn = originalColumns[i];
            bestSolution_[i] = bestSolution_[jColumn];
          }
        }
        originalObject = object_;
        // object number or -1
        int *temp = new int[nOrig];
        int iColumn;
        for (iColumn = 0; iColumn < nOrig; iColumn++)
          temp[iColumn] = -1;
        int iObject;
        int nNonInt = 0;
        for (iObject = 0; iObject < numberOriginalObjects; iObject++) {
          iColumn = originalObject[iObject]->columnNumber();
          if (iColumn < 0) {
            nNonInt++;
          } else {
            temp[iColumn] = iObject;
          }
        }
        int numberNewIntegers = 0;
        int numberOldIntegers = 0;
        int numberOldOther = 0;
        for (iColumn = 0; iColumn < numberColumns; iColumn++) {
          int jColumn = originalColumns[iColumn];
          if (temp[jColumn] >= 0) {
            int iObject = temp[jColumn];
            CbcSimpleInteger *obj = dynamic_cast< CbcSimpleInteger * >(originalObject[iObject]);
            if (obj)
              numberOldIntegers++;
            else
              numberOldOther++;
          } else if (isInteger(iColumn)) {
            numberNewIntegers++;
          }
        }
        /*
                  Allocate an array to hold the indices of the integer
           variables. Make a large enough array for all objects
                */
        numberObjects_ = numberNewIntegers + numberOldIntegers + numberOldOther + nNonInt;
        object_ = new OsiObject *[numberObjects_];
        delete[] integerVariable_;
        integerVariable_ = new int[numberNewIntegers + numberOldIntegers];
        /*
                  Walk the variables again, filling in the indices and creating
           objects for the integer variables. Initially, the objects hold the
           index and upper & lower bounds.
                */
        numberIntegers_ = 0;
        int n = originalColumns[numberColumns - 1] + 1;
        int *backward = new int[n];
        int i;
        for (i = 0; i < n; i++)
          backward[i] = -1;
        for (i = 0; i < numberColumns; i++)
          backward[originalColumns[i]] = i;
        for (iColumn = 0; iColumn < numberColumns; iColumn++) {
          int jColumn = originalColumns[iColumn];
          if (temp[jColumn] >= 0) {
            int iObject = temp[jColumn];
            CbcSimpleInteger *obj = dynamic_cast< CbcSimpleInteger * >(originalObject[iObject]);
            if (obj) {
              object_[numberIntegers_] = originalObject[iObject]->clone();
              // redo ids etc
              // object_[numberIntegers_]->resetSequenceEtc(numberColumns,originalColumns);
              object_[numberIntegers_]->resetSequenceEtc(numberColumns,
                backward);
              integerVariable_[numberIntegers_++] = iColumn;
            }
          } else if (isInteger(iColumn)) {
            object_[numberIntegers_] = new CbcSimpleInteger(this, iColumn);
            integerVariable_[numberIntegers_++] = iColumn;
          }
        }
        delete[] backward;
        numberObjects_ = numberIntegers_;
        // Now append other column stuff
        for (iColumn = 0; iColumn < numberColumns; iColumn++) {
          int jColumn = originalColumns[iColumn];
          if (temp[jColumn] >= 0) {
            int iObject = temp[jColumn];
            CbcSimpleInteger *obj = dynamic_cast< CbcSimpleInteger * >(originalObject[iObject]);
            if (!obj) {
              object_[numberObjects_] = originalObject[iObject]->clone();
              // redo ids etc
              CbcObject *obj = dynamic_cast< CbcObject * >(object_[numberObjects_]);
              assert(obj);
              obj->redoSequenceEtc(this, numberColumns, originalColumns);
              numberObjects_++;
            }
          }
        }
        // now append non column stuff
        for (iObject = 0; iObject < numberOriginalObjects; iObject++) {
          iColumn = originalObject[iObject]->columnNumber();
          if (iColumn < 0) {
            // already has column numbers changed
            object_[numberObjects_] = originalObject[iObject]->clone();
            numberObjects_++;
          }
        }
        delete[] temp;
        if (!numberObjects_)
          handler_->message(CBC_NOINT, messages_) << CoinMessageEol;
      } else {
        int numberColumns = getNumCols();
        CglPreProcess *process = strategy_->process();
        assert(process);
        const int *originalColumns = process->originalColumns();
#ifdef CHECK_KNOWN_SOLUTION
        // try and redo debugger
        OsiRowCutDebugger *debugger = const_cast< OsiRowCutDebugger * >(solver_->getRowCutDebuggerAlways());
        if (debugger)
          debugger->redoSolution(numberColumns, originalColumns);
#endif
      }
    } else {
      // no preprocessing
      originalSolver = nullptr;
    }
    strategy_->setupCutGenerators(*this);
    strategy_->setupHeuristics(*this);
    // Set strategy print level to models
    strategy_->setupPrinting(*this, handler_->logLevel());
  }
  eventHappened_ = false;
  progressStopRequested_ = false;
  CbcEventHandler *eventHandler = getEventHandler();
  if (eventHandler) {
    eventHandler->setModel(this);
    // and signal model set up
    eventHandler->event(CbcEventHandler::startUp);
  }
#define CLIQUE_ANALYSIS
#ifdef CLIQUE_ANALYSIS
  // set up for probing
  // If we're doing clever stuff with cliques, additional info here.
  if ((specialOptions_ & 2048) == 0)
    probingInfo_ = new CglTreeProbingInfo(solver_);
  else
    probingInfo_ = nullptr;
#else
  probingInfo_ = nullptr;
#endif

  // Try for dominated columns
  if ((specialOptions_ & 64) != 0) {
    CglDuplicateRow dupcuts(solver_);
    dupcuts.setMode(2);
    CglStored *storedCuts = dupcuts.outDuplicates(solver_);
    if (storedCuts) {
      COIN_DETAIL_PRINT(printf("adding dup cuts\n"));
      addCutGenerator(storedCuts, 1, "StoredCuts from dominated", true, false,
        false, -200);
    }
  }
  if (!nodeCompare_)
    nodeCompare_ = new CbcCompareDefault();
  ;
  // See if hot start wanted
  CbcCompareBase *saveCompare = nullptr;
  double hotstartObjectiveValue = COIN_DBL_MAX;
  // User supplied hotstart. Adapt for preprocessing.
  if (hotstartSolution_) {
    if (strategy_ && strategy_->preProcessState() > 0) {
      CglPreProcess *process = strategy_->process();
      assert(process);
      int n = solver_->getNumCols();
      const int *originalColumns = process->originalColumns();
      // columns should be in order ... but
      double *tempS = new double[n];
      for (int i = 0; i < n; i++) {
        int iColumn = originalColumns[i];
        tempS[i] = hotstartSolution_[iColumn];
      }
      delete[] hotstartSolution_;
      hotstartSolution_ = tempS;
      if (hotstartPriorities_) {
        int *tempP = new int[n];
        for (int i = 0; i < n; i++) {
          int iColumn = originalColumns[i];
          tempP[i] = hotstartPriorities_[iColumn];
        }
        delete[] hotstartPriorities_;
        hotstartPriorities_ = tempP;
      }
    }
    saveCompare = nodeCompare_;
    // depth first
    nodeCompare_ = new CbcCompareDepth();
    hotstartObjectiveValue = getCutoff();
  }
  if (!problemFeasibility_)
    problemFeasibility_ = new CbcFeasibilityBase();
#ifdef CBC_DEBUG
  std::string problemName;
  solver_->getStrParam(OsiProbName, problemName);
  printf("Problem name - %s\n", problemName.c_str());
  solver_->setHintParam(OsiDoReducePrint, false, OsiHintDo, 0);
#endif
  /*
      Assume we're done, and see if we're proven wrong.
    */
  status_ = 0;
  secondaryStatus_ = 0;
  phase_ = 0;
  /*
      Scan the variables, noting the integer variables. Create an
      CbcSimpleInteger object for each integer variable.
    */
  findIntegers(false);
  // Say not dynamic pseudo costs
  ownership_ &= ~0x40000000;
  // If dynamic pseudo costs then do
  if (numberBeforeTrust_)
    convertToDynamic();
  // Set up char array to say if integer (speed)
  delete[] integerInfo_;
  {
    int n = solver_->getNumCols();
    integerInfo_ = new char[n];
    for (int i = 0; i < n; i++) {
      if (solver_->isInteger(i))
        integerInfo_[i] = 1;
      else
        integerInfo_[i] = 0;
    }
  }
  if (preferredWay_) {
    // set all unset ones
    for (int iObject = 0; iObject < numberObjects_; iObject++) {
      CbcObject *obj = dynamic_cast< CbcObject * >(object_[iObject]);
      if (obj && !obj->preferredWay())
        obj->setPreferredWay(preferredWay_);
    }
  }
  /*
      Ensure that objects on the lists of OsiObjects, heuristics, and cut
      generators attached to this model all refer to this model.
    */
  synchronizeModel();
  if (!solverCharacteristics_) {
    OsiBabSolver *solverCharacteristics = dynamic_cast< OsiBabSolver * >(solver_->getAuxiliaryInfo());
    if (solverCharacteristics) {
      solverCharacteristics_ = solverCharacteristics;
    } else {
      // replace in solver
      OsiBabSolver defaultC;
      solver_->setAuxiliaryInfo(&defaultC);
      solverCharacteristics_ = dynamic_cast< OsiBabSolver * >(solver_->getAuxiliaryInfo());
    }
  }

  solverCharacteristics_->setSolver(solver_);
  // Set so we can tell we are in initial phase in resolve
  continuousObjective_ = -COIN_DBL_MAX;
  /*
      Solve the relaxation.

      Apparently there are circumstances where this will be non-trivial ---
     i.e., we've done something since initialSolve that's trashed the solution
     to the continuous relaxation.
    */
  /* Tell solver we are in Branch and Cut
       Could use last parameter for subtle differences */
  solver_->setHintParam(OsiDoInBranchAndCut, true, OsiHintDo, nullptr);
  {
    OsiClpSolverInterface *clpSolver = dynamic_cast< OsiClpSolverInterface * >(solver_);
    if (clpSolver) {
      if (this->keepNamesPreproc == false)
        solver_->setIntParam(OsiNameDiscipline, 0);
      ClpSimplex *clpSimplex = clpSolver->getModelPtr();
      if ((specialOptions_ & 32) == 0) {
        // take off names (unless going to be saving)
        int nameDisc;
        solver_->getIntParam(OsiNameDiscipline, nameDisc);
        if ((numberAnalyzeIterations_ >= 0 || (-numberAnalyzeIterations_ & 64) == 0) && (!nameDisc))
          clpSimplex->dropNames();
      }
      // no crunch if mostly continuous
      if ((clpSolver->specialOptions() & (1 + 8)) != (1 + 8)) {
        int numberColumns = solver_->getNumCols();
        if (numberColumns > 1000 && numberIntegers_ * 4 < numberColumns)
          clpSolver->setSpecialOptions(clpSolver->specialOptions() & (~1));
      }
      // #define NO_CRUNCH
#ifdef NO_CRUNCH
      printf("TEMP switching off crunch\n");
      int iOpt = clpSolver->specialOptions();
      iOpt &= ~1;
      iOpt |= 65536;
      clpSolver->setSpecialOptions(iOpt);
      int options = clpSolver->getModelPtr()->specialOptions() | 2097152;
      clpSolver->getModelPtr()->setSpecialOptions(options);
#endif
    }
  }
  bool feasible;
  numberSolves_ = 0;
  if (!parentModel_) {
    int numberOdd = 0;
    moreSpecialOptions2_ &= ~65536; // say no lazy constraints
    // check
    int numberSOS = 0;
    hasNonCbcObjects_ = false;
    for (int i = 0; i < numberObjects_; i++) {
      CbcSimpleInteger *obj = dynamic_cast< CbcSimpleInteger * >(object_[i]);
      if (!obj) {
        numberOdd++;
        if (dynamic_cast< CbcSOS * >(object_[i]))
          numberSOS++;
        if (!dynamic_cast< CbcObject * >(object_[i]))
          hasNonCbcObjects_ = true;
      }
    }
    if (numberOdd) {
      moreSpecialOptions_ |= 1073741824;
      // also switch off checking for restart (as preprocessing may be odd)
#ifdef CBC_EXPERIMENT_JJF
      if (numberOdd > numberSOS)
#endif
        specialOptions_ &= ~(512 | 32768);
    }
    // see if lazy constraints
    bool needCuts = false;
    for (int i = 0; i < numberCutGenerators_; i++) {
      bool generate = generator_[i]->atSolution();
      if (generate) {
        needCuts = true;
      }
    }
    // Solvers that add cuts at solutions (OsiBabSolver type 3, e.g. Bonmin's
    // OA algorithms) already handle atSolution generators and add rows
    // directly, so do not treat those generators as lazy constraints
    if (needCuts && !solverCharacteristics_->solutionAddsCuts()) {
      moreSpecialOptions2_ |= 65536; // lazy constraints
      // switch off nauty
      moreSpecialOptions2_ &= ~(128 | 256);
    }
  }
  // If NLP then we assume already solved outside branchAndbound
  if (!solverCharacteristics_->solverType() || solverCharacteristics_->solverType() == 4) {
    feasible = resolve(nullptr, 0) != 0;
  } else {
    // pick up given status
    feasible = (solver_->isProvenOptimal() && !solver_->isDualObjectiveLimitReached());
  }
  if (problemFeasibility_->feasible(this, 0) < 0) {
    feasible = false; // pretend infeasible
  }
  numberSavedSolutions_ = 0;
  int saveNumberStrong = numberStrong_;
  int saveNumberBeforeTrust = numberBeforeTrust_;
  /*
      If the linear relaxation of the root is infeasible, bail out now.
     Otherwise, continue with processing the root node.
    */
  if (!feasible) {
    status_ = 0;
    if (solver_->isAbandoned() || resolveHitTimeLimit(solver_)
      || maximumSecondsReached()) {
      // The root LP resolve above didn't actually prove anything -- it was
      // cut short by the remaining time budget (typically because
      // preprocessing itself already consumed nearly all of it) or
      // abandoned for numerical reasons. Report an honest "stopped on
      // time" rather than falsely claiming the relaxation is infeasible
      // (see resolveHitTimeLimit()).
      handler_->message(CBC_MAXTIME, messages_) << CoinMessageEol;
      secondaryStatus_ = 4;
      status_ = 1;
    } else if (!solver_->isProvenDualInfeasible()) {
      handler_->message(CBC_INFEAS, messages_) << CoinMessageEol;
      secondaryStatus_ = 1;
    } else {
      handler_->message(CBC_UNBOUNDED, messages_) << CoinMessageEol;
      secondaryStatus_ = 7;
    }
    originalContinuousObjective_ = COIN_DBL_MAX;
    if (bestSolution_ && ((specialOptions_ & 8388608) == 0 || (specialOptions_ & 2048) != 0)) {
      // best solution found by various heuristics - set solution
      char general[200];
      sprintf(general, "Solution of %g already found by heuristic",
        trueBestObjValue());
      messageHandler()->message(CBC_GENERAL, messages())
        << general << CoinMessageEol;
      setCutoff(1.0e50); // As best solution should be worse than cutoff
      // change cutoff as constraint if wanted
      if (cutoffRowNumber_ >= 0) {
        if (solver_->getNumRows() > cutoffRowNumber_)
          solver_->setRowUpper(cutoffRowNumber_, 1.0e50);
      }
      // also in continuousSolver_
      if (continuousSolver_) {
        // Solvers know about direction
        double direction = solver_->getObjSenseInCbc();
        continuousSolver_->setDblParam(OsiDualObjectiveLimit,
          1.0e50 * direction);
      } else {
        continuousSolver_ = solver_->clone();
      }
      phase_ = 5;
      double increment = getDblParam(CbcModel::CbcCutoffIncrement);
      if ((specialOptions_ & 4) == 0)
        bestObjective_ += 100.0 * increment + 1.0e-3; // only set if we are going to solve
      setBestSolution(CBC_END_SOLUTION, bestObjective_, bestSolution_, 1);
      {
        // Diagnostic timing: same unguarded warm-started resolve() as the
        // main "search finished" path below -- see the detailed comment
        // there for why this can be slow and silent on large/degenerate
        // models, and why resetting to an all-slack basis first avoids it.
        double finalResolveStart = CoinWallclockTime();
        // checkSolution() (called by setBestSolution() above) has just fixed
        // every integer variable's bounds to bestSolution_'s values. If that
        // leaves (almost) no free columns, every value is already known --
        // there is nothing left to solve for, so resolving from whatever
        // stale basis continuousSolver_ still holds only forces pointless
        // simplex work to rediscover values we already have. Reset to an
        // empty (all-slack) warm start first, exactly as checkSolution()'s
        // own allSlack path does, so this converges immediately instead.
        bool allSlackFP = numberIntegers_ * 4 > continuousSolver_->getNumCols() || continuousSolver_->getNumCols() < 10000;
        if (allSlackFP) {
          CoinWarmStartBasis *slackFP = dynamic_cast< CoinWarmStartBasis * >(continuousSolver_->getEmptyWarmStart());
          continuousSolver_->setWarmStart(slackFP);
          delete slackFP;
        }
        continuousSolver_->resolve();
        double finalResolveElapsed = CoinWallclockTime() - finalResolveStart;
        if (messageHandler()->logLevel() >= 1 && finalResolveElapsed > 1.0) {
          printf("  Post-summary continuousSolver_->resolve() (fathoming path) took %.2fs\n",
            finalResolveElapsed);
          fflush(stdout);
        }
      }
      if (!continuousSolver_->isProvenOptimal()) {
        continuousSolver_->messageHandler()->setLogLevel(2);
        continuousSolver_->initialSolve();
      }
      delete solver_;
      solverCharacteristics_ = nullptr;
      solver_ = continuousSolver_;
      setPointers(solver_);
      continuousSolver_ = nullptr;
    }
    solverCharacteristics_ = nullptr;
    if (flipObjective)
      flipModel();
    return;
  } else if (!numberObjects_) {
    // nothing to do
    // Undo preprocessing performed during BaB.
    if (strategy_ && strategy_->preProcessState() > 0) {
      // undo preprocessing
      CglPreProcess *process = strategy_->process();
      assert(process);
      int n = originalSolver->getNumCols();
      if (bestSolution_) {
        delete[] bestSolution_;
        bestSolution_ = new double[n];
        process->postProcess(*solver_);
      }
      strategy_->deletePreProcess();
      // Solution now back in originalSolver
      delete solver_;
      solver_ = originalSolver;
      if (bestSolution_) {
        bestObjective_ = solver_->getObjValue() * solver_->getObjSenseInCbc();
        memcpy(bestSolution_, solver_->getColSolution(), n * sizeof(double));
      }
      // put back original objects if there were any
      if (originalObject) {
        int iColumn;
        assert(ownObjects_);
        for (iColumn = 0; iColumn < numberObjects_; iColumn++)
          delete object_[iColumn];
        delete[] object_;
        numberObjects_ = numberOriginalObjects;
        object_ = originalObject;
        delete[] integerVariable_;
        numberIntegers_ = 0;
        for (iColumn = 0; iColumn < n; iColumn++) {
          if (solver_->isInteger(iColumn))
            numberIntegers_++;
        }
        integerVariable_ = new int[numberIntegers_];
        numberIntegers_ = 0;
        for (iColumn = 0; iColumn < n; iColumn++) {
          if (solver_->isInteger(iColumn))
            integerVariable_[numberIntegers_++] = iColumn;
        }
      }
    }
    if (flipObjective)
      flipModel();
    solverCharacteristics_ = nullptr;
    bestObjective_ = solver_->getObjValue() * solver_->getObjSense();
    int numberColumns = solver_->getNumCols();
    delete[] bestSolution_;
    bestSolution_ = new double[numberColumns];
    CoinCopyN(solver_->getColSolution(), numberColumns, bestSolution_);
    return;
  }
  /*
      See if we're using the Osi side of the branching hierarchy. If so, either
      convert existing CbcObjects to OsiObjects, or generate them fresh. In the
      first case, CbcModel owns the objects on the object_ list. In the second
      case, the solver holds the objects and object_ simply points to the
      solver's list.

      080417 The conversion code here (the block protected by `if (obj)') cannot
      possibly be correct. On the Osi side, descent is OsiObject -> OsiObject2
     -> all other Osi object classes. On the Cbc side, it's OsiObject ->
     CbcObject
      -> all other Cbc object classes. It's structurally impossible for any Osi
      object to descend from CbcObject. The only thing I can see is that this is
      really dead code, and object detection is now handled from the Osi side.
    */
  // Convert to Osi if wanted
  // OsiBranchingInformation * persistentInfo = NULL;
  if (branchingMethod_ && branchingMethod_->chooseMethod()) {
    // persistentInfo = new OsiBranchingInformation(solver_);
    if (numberOriginalObjects) {
      for (int iObject = 0; iObject < numberObjects_; iObject++) {
        CbcObject *obj = dynamic_cast< CbcObject * >(object_[iObject]);
        if (obj) {
          CbcSimpleInteger *obj2 = dynamic_cast< CbcSimpleInteger * >(obj);
          if (obj2) {
            // back to Osi land
            object_[iObject] = obj2->osiObject();
            delete obj;
          } else {
            OsiSimpleInteger *obj3 = dynamic_cast< OsiSimpleInteger * >(obj);
            if (!obj3) {
              OsiSOS *obj4 = dynamic_cast< OsiSOS * >(obj);
              if (!obj4) {
                CbcSOS *obj5 = dynamic_cast< CbcSOS * >(obj);
                if (obj5) {
                  // back to Osi land
                  object_[iObject] = obj5->osiObject(solver_);
                } else {
                  printf("Code up CbcObject type in Osi land\n");
                  abort();
                }
              }
            }
          }
        }
      }
      // and add to solver
      // if (!solver_->numberObjects()) {
      solver_->addObjects(numberObjects_, object_);
      //} else {
      // if (solver_->numberObjects()!=numberOriginalObjects) {
      // printf("should have trapped that solver has objects before\n");
      // abort();
      //}
      //}
    } else {
      /*
              As of 080104, findIntegersAndSOS is misleading --- the default OSI
              implementation finds only integers.
            */
      // do from solver
      deleteObjects(false);
      solver_->findIntegersAndSOS(false);
      numberObjects_ = solver_->numberObjects();
      object_ = solver_->objects();
      ownObjects_ = false;
    }
    branchingMethod_->chooseMethod()->setSolver(solver_);
  }
  // take off heuristics if have to (some do not work with SOS, for example)
  // object should know what's safe.
  {
    int numberOdd = 0;
    int numberSOS = 0;
    for (int i = 0; i < numberObjects_; i++) {
      if (!object_[i]->canDoHeuristics())
        numberOdd++;
      CbcSOS *obj = dynamic_cast< CbcSOS * >(object_[i]);
      if (obj)
        numberSOS++;
    }
    if (numberOdd) {
      if (numberHeuristics_ && (specialOptions_ & 1024) == 0) {
        int k = 0;
        for (int i = 0; i < numberHeuristics_; i++) {
          if (!heuristic_[i]->canDealWithOdd())
            delete heuristic_[i];
          else
            heuristic_[k++] = heuristic_[i];
        }
        if (!k) {
          delete[] heuristic_;
          heuristic_ = nullptr;
        }
        numberHeuristics_ = k;
        handler_->message(CBC_HEURISTICS_OFF, messages_)
          << numberOdd << CoinMessageEol;
      }
      // If odd switch off AddIntegers
      specialOptions_ &= ~65536;
      // switch off fast nodes for now
      fastNodeDepth_ = -1;
      moreSpecialOptions_ &= ~33554432; // no diving
    } else if (numberSOS) {
      specialOptions_ |= 128; // say can do SOS in dynamic mode
      // switch off fast nodes for now
      fastNodeDepth_ = -1;
      moreSpecialOptions_ &= ~33554432; // no diving
    }
    if (!numberStrong_ && fastNodeDepth_ > 0) {
      // does not work if no strong
      fastNodeDepth_ = -1;
    }
    if (numberThreads_ > 0 && ((threadMode_ & 1) == 0 || fastNodeDepth_ <= 0)) {
      /* switch off fast nodes for now (unless user really wants)
         Trouble is that by time mini bab finishes code is
         looking at a different node
      */
      bool switchOff = true;
      OsiClpSolverInterface *clpSolver
        = dynamic_cast< OsiClpSolverInterface * >(solver_);
      if (clpSolver) {
        ClpSimplex *clpSimplex = clpSolver->getModelPtr();
        if ((clpSimplex->moreSpecialOptions() & 2048) != 0)
          switchOff = false;
      }
      if (switchOff)
        fastNodeDepth_ = -1;
    }
    if ((moreSpecialOptions2_ & 65536) != 0
      && (fastNodeDepth_ != -1 || (moreSpecialOptions_ & 33554432) != 0)) {
      /* Lazy constraints (cut generators called at solutions). The mini
         branch and bound (CbcGeneralDepth, ClpSimplex::fathomMany) searches
         in Clp without them: it takes an integer point that a lazy
         constraint cuts off as its incumbent and prunes the rest of the
         subtree against it. setBestSolution() rejects the point afterwards,
         but the pruned part is lost, and a worse solution can end up
         reported as optimal. So switch it off, as for SOS above. */
      fastNodeDepth_ = -1;
      moreSpecialOptions_ &= ~33554432; // no diving
      handler_->message(CBC_GENERAL, messages_)
        << "Mini branch and bound switched off (lazy constraints)"
        << CoinMessageEol;
    }
  }
  // Save objective (just so user can access it)
  originalContinuousObjective_ = solver_->getObjValue() * solver_->getObjSenseInCbc();
  bestPossibleObjective_ = originalContinuousObjective_;
  if (lpStoppedOnTimeLimit(solver_, maximumSecondsReached()))
    bestPossibleObjective_ = -COIN_DBL_MAX; // no bound yet
  sumChangeObjective1_ = 0.0;
  sumChangeObjective2_ = 0.0;
  /*
      OsiRowCutDebugger knows an optimal answer for a subset of MIP problems.
      Assuming it recognises the problem, when called upon it will check a cut
     to see if it cuts off the optimal answer.
    */
  // If debugger exists set specialOptions_ bit - but not in a heuristic's
  // sub-model (parentModel_ is set only there, by
  // CbcHeuristic::smallBranchAndBound(), which switches the bit off). Its
  // solver still carries the debugger, but it solves a different,
  // preprocessed problem, of which the debugger's solution need not be a
  // solution, so every check against it would be a false alarm.
  if (solver_->getRowCutDebuggerAlways() && !parentModel_) {
    specialOptions_ |= 1;
  }

#ifdef CBC_DEBUG
  if ((specialOptions_ & 1) == 0)
    solver_->activateRowCutDebugger(problemName.c_str());
  if (solver_->getRowCutDebuggerAlways())
    specialOptions_ |= 1;
#endif

  /*
      Begin setup to process a feasible root node.
    */
  bestObjective_ = std::min(bestObjective_, 1.0e50);
  if (!bestSolution_) {
    numberSolutions_ = 0;
    incumbentCount_ = 0;
    numberHeuristicSolutions_ = 0;
  }
  stateOfSearch_ = 0;
  // Everything is minimization
  {
    // needed to sync cutoffs
    double value;
    solver_->getDblParam(OsiDualObjectiveLimit, value);
    dblParam_[CbcCurrentCutoff] = value * solver_->getObjSenseInCbc();
  }
  double cutoff = getCutoff();
  double direction = solver_->getObjSenseInCbc();
  dblParam_[CbcOptimizationDirection] = direction;
  if (cutoff < 1.0e20 && direction < 0.0)
    messageHandler()->message(CBC_CUTOFF_WARNING1, messages())
      << cutoff << -cutoff << CoinMessageEol;
  if (cutoff > bestObjective_)
    cutoff = bestObjective_;
  setCutoff(cutoff);
  /*
      We probably already have a current solution, but just in case ...
    */
  int numberColumns = getNumCols();
  if (!currentSolution_)
    currentSolution_ = new double[numberColumns];
  testSolution_ = currentSolution_;
  /*
      Create a copy of the solver, thus capturing the original (root node)
      constraint system (aka the continuous system).
    */
  delete continuousSolver_;
  continuousSolver_ = solver_->clone();
#ifdef CONFLICT_CUTS
  if ((moreSpecialOptions_ & 4194304) != 0) {
    OsiClpSolverInterface *clpSolver = dynamic_cast< OsiClpSolverInterface * >(solver_);
    if (clpSolver) {
      int specialOptions = clpSolver->getModelPtr()->specialOptions();
      // 2097152 switches on rays in crunch
      if (!parentModel_)
        clpSolver->getModelPtr()->setSpecialOptions(specialOptions | 32 | 2097152);
      else
        clpSolver->getModelPtr()->setSpecialOptions(specialOptions & ~(32 | 2097152));
    }
  }
#endif
#ifdef CBC_HAS_NAUTY
  // maybe allow on fix and restart later
  if ((moreSpecialOptions2_ & (128 | 256)) != 0) {
    if ((specialOptions_ & 2048) == 0 && numberIntegers_ == numberObjects_) {
      symmetryInfo_ = new CbcSymmetry();
      symmetryInfo_->setupSymmetry(this);
      int numberGenerators = symmetryInfo_->statsOrbits(this, 0);
      if (!symmetryInfo_->numberUsefulOrbits() && (moreSpecialOptions2_ & (128 | 256)) != (128 | 256)) {
        delete symmetryInfo_;
        symmetryInfo_ = nullptr;
        moreSpecialOptions2_ &= ~(128 | 256 | 131072);
      }
      if ((moreSpecialOptions2_ & (128 | 256)) == (128 | 256)) {
        if ((moreSpecialOptions2_ & 131072) != 0) {
          // keep it simple
          moreSpecialOptions2_ &= ~(128 | 256);
          rootSymmetryInfo_ = symmetryInfo_;
          symmetryInfo_ = nullptr;
        }
      }
    } else {
      // small B&B
      moreSpecialOptions2_ &= ~(128 | 256 | 131072);
    }
  }
#endif

  // add cutoff as constraint if wanted
  if (cutoffRowNumber_ == -2) {
    if (!parentModel_) {
      int numberColumns = solver_->getNumCols();
      double *obj = CoinCopyOfArray(solver_->getObjCoefficients(), numberColumns);
      int *indices = new int[numberColumns];
      int n = 0;
      for (int i = 0; i < numberColumns; i++) {
        if (obj[i]) {
          indices[n] = i;
          obj[n++] = obj[i];
        }
      }
      if (n) {
        double cutoff = getCutoff();
        // relax a little bit
        cutoff += 1.0e-4;
        double offset;
        solver_->getDblParam(OsiObjOffset, offset);
        cutoffRowNumber_ = solver_->getNumRows();
        solver_->addRow(n, indices, obj, -COIN_DBL_MAX,
          std::min(cutoff, 1.0e25) + offset);
      } else {
        // no objective!
        cutoffRowNumber_ = -1;
      }
      delete[] indices;
      delete[] obj;
    } else {
      // switch off
      cutoffRowNumber_ = -1;
    }
  }
  numberRowsAtContinuous_ = getNumRows();
  solver_->saveBaseModel();
  /*
      Check the objective to see if we can deduce a nontrivial increment. If
      it's better than the current value for CbcCutoffIncrement, it'll be
      installed.
    */
  if (solverCharacteristics_->reducedCostsAccurate())
    analyzeObjective();
  {
    // may be able to change cutoff now
    double cutoff = getCutoff();
    double increment = getDblParam(CbcModel::CbcCutoffIncrement);
    if (cutoff > bestObjective_ - increment) {
      cutoff = bestObjective_ - increment;
      setCutoff(cutoff);
    }
  }
  // Possible save of pivot method
  ClpDualRowPivot *savePivotMethod = nullptr;
  {
    // pass tolerance and increment to solver
    OsiClpSolverInterface *clpSolver = dynamic_cast< OsiClpSolverInterface * >(solver_);
    if (clpSolver)
      clpSolver->setStuff(getIntegerTolerance(), getCutoffIncrement());
#ifdef CLP_RESOLVE
    if ((moreSpecialOptions_ & 1048576) != 0 && !parentModel_ && clpSolver) {
      resolveClp(clpSolver, 0);
    }
#endif
  }
  /*
      Set up for cut generation. addedCuts_ holds the cuts which are relevant
     for the active subproblem. whichGenerator will be used to record the
     generator that produced a given cut.
    */
#define INITIAL_MAXIMUM_WHICH 1000
  maximumWhich_ = INITIAL_MAXIMUM_WHICH;
  delete[] whichGenerator_;
  whichGenerator_ = new int[maximumWhich_];
  memset(whichGenerator_, 0, maximumWhich_ * sizeof(int));
  maximumNumberCuts_ = 0;
  currentNumberCuts_ = 0;
  delete[] addedCuts_;
  addedCuts_ = nullptr;
  OsiObject **saveObjects = nullptr;
  maximumRows_ = numberRowsAtContinuous_;
  currentDepth_ = 0;
  workingBasis_.resize(maximumRows_, numberColumns);
  /*
      Set up an empty heap and associated data structures to hold the live set
      (problems which require further exploration).
    */
  CbcCompareDefault *compareActual = dynamic_cast< CbcCompareDefault * >(nodeCompare_);
  if (compareActual) {
    compareActual->resetDive();
    compareActual->setBestPossible(direction * solver_->getObjValue());
    compareActual->setCutoff(getCutoff());
  }
  tree_->setComparison(*nodeCompare_);
  /*
      Used to record the path from a node to the root of the search tree, so
     that we can then traverse from the root to the node when restoring a
     subproblem.
    */
  maximumDepth_ = 10;
  delete[] walkback_;
  walkback_ = new CbcNodeInfo *[maximumDepth_];
  lastDepth_ = 0;
  delete[] lastNodeInfo_;
  lastNodeInfo_ = new CbcNodeInfo *[maximumDepth_];
  memset(lastNodeInfo_, 0, maximumDepth_ * sizeof(CbcNodeInfo *));
  delete[] lastNumberCuts_;
  lastNumberCuts_ = new int[maximumDepth_];
  memset(lastNumberCuts_, 0, maximumDepth_ * sizeof(int));
  maximumCuts_ = 100;
  lastNumberCuts2_ = 0;
  delete[] lastCut_;
  lastCut_ = new const OsiRowCut *[maximumCuts_];
  /*
      Used to generate bound edits for CbcPartialNodeInfo.
    */
  double *lowerBefore = new double[numberColumns];
  double *upperBefore = new double[numberColumns];
  /*
    Set up to run heuristics and generate cuts at the root node. The heavy
    lifting is hidden inside the calls to doHeuristicsAtRoot and solveWithCuts.

    To start, tell cut generators they can be a bit more aggressive at the
    root node.

    QUESTION: phase_ = 0 is documented as `initial solve', phase = 1 as `solve
        with cuts at root'. Is phase_ = 1 the correct indication when
        doHeurisiticsAtRoot is called to run heuristics outside of the main
        cut / heurisitc / reoptimise loop in solveWithCuts?

      Generate cuts at the root node and reoptimise. solveWithCuts does the
    heavy lifting. It will iterate a generate/reoptimise loop (including reduced
    cost fixing) until no cuts are generated, the change in objective falls off,
    or the limit on the number of rounds of cut generation is exceeded.

      At the end of all this, any cuts will be recorded in cuts and also
      installed in the solver's constraint system. We'll have reoptimised, and
      removed any slack cuts (numberOldActiveCuts_ and numberNewCuts_ have been
      adjusted accordingly).

      Tell cut generators they can be a bit more aggressive at root node

      TODO: Why don't we make a copy of the solution after solveWithCuts?
      TODO: If numberUnsatisfied == 0, don't we have a solution?
    */
  phase_ = 1;
  int iCutGenerator;
  for (iCutGenerator = 0; iCutGenerator < numberCutGenerators_;
    iCutGenerator++) {
    // If parallel switch off global cuts
    if (numberThreads_) {
      generator_[iCutGenerator]->setGlobalCuts(false);
      generator_[iCutGenerator]->setGlobalCutsAtRoot(false);
    }
    CglCutGenerator *generator = generator_[iCutGenerator]->generator();
    generator->setAggressiveness(generator->getAggressiveness() + 100);
    if (!generator->canDoGlobalCuts())
      generator->setGlobalCuts(false);
  }
  OsiCuts cuts;
  int anyAction = -1;
  numberOldActiveCuts_ = 0;
  numberNewCuts_ = 0;
  // Array to mark solution
  delete[] usedInSolution_;
  usedInSolution_ = new int[numberColumns];
  CoinZeroN(usedInSolution_, numberColumns);
  /*
      For printing totals and for CbcNode (numberNodes_)
    */
  numberIterations_ = 0;
  numberNodes_ = 0;
  numberNodes2_ = 0;
  maximumStatistics_ = 0;
  maximumDepthActual_ = 0;
  numberDJFixed_ = 0.0;
  if (!parentModel_) {
    if ((specialOptions_ & 262144) != 0) {
      // create empty stored cuts
      // storedRowCuts_ = new CglStored(solver_->getNumCols());
    } else if ((specialOptions_ & 524288) != 0 && storedRowCuts_) {
      // tighten and set best solution
      // A) tight bounds on integer variables
      /*
                storedRowCuts_ are coming in from outside, probably for
         nonlinear. John was unsure about origin.
            */
      const double *lower = solver_->getColLower();
      const double *upper = solver_->getColUpper();
      const double *tightLower = storedRowCuts_->tightLower();
      const double *tightUpper = storedRowCuts_->tightUpper();
      int nTightened = 0;
      for (int i = 0; i < numberIntegers_; i++) {
        int iColumn = integerVariable_[i];
        if (tightLower[iColumn] > lower[iColumn]) {
          nTightened++;
          solver_->setColLower(iColumn, tightLower[iColumn]);
        }
        if (tightUpper[iColumn] < upper[iColumn]) {
          nTightened++;
          solver_->setColUpper(iColumn, tightUpper[iColumn]);
        }
      }
      if (nTightened)
        COIN_DETAIL_PRINT(
          printf("%d tightened by alternate cuts\n", nTightened));
      if (storedRowCuts_->bestObjective() < bestObjective_) {
        // B) best solution
        double objValue = storedRowCuts_->bestObjective();
        setBestSolution(CBC_SOLUTION, objValue, storedRowCuts_->bestSolution());
        // Do heuristics
        // Allow RINS
        for (int i = 0; i < numberHeuristics_; i++) {
          CbcHeuristicRINS *rins = dynamic_cast< CbcHeuristicRINS * >(heuristic_[i]);
          if (rins) {
            rins->setLastNode(-100);
          }
        }
      }
    }
  }
#ifdef SWITCH_VARIABLES
  // see if any switching variables
  if (numberIntegers_ < solver_->getNumCols())
    findSwitching();
#endif
  /*
      Run heuristics at the root. This is the only opportunity to run FPump; it
      will be removed from the heuristics list by doHeuristicsAtRoot.
    */
  // See if multiple runs wanted
  CbcModel **rootModels = nullptr;
  rootBundle *bundle = nullptr;
  if (!parentModel_ && multipleRootTries_ % 100) {
    double rootTimeCpu = CoinCpuTime();
    double startTimeRoot = CoinGetTimeOfDay();
    int numberRootThreads = 1;
    /* undocumented fine tuning
         aabbcc where cc is number of tries
         bb if nonzero is number of threads
         aa if nonzero just do heuristics
      */
    int numberModels = multipleRootTries_ % 100;
#ifdef CBC_THREAD
    numberRootThreads = (multipleRootTries_ / 100) % 100;
    if (!numberRootThreads) {
      if (numberThreads_ < 2)
        numberRootThreads = numberModels;
      else
        numberRootThreads = std::min(numberThreads_, numberModels);
    }
#endif
    int otherOptions = (multipleRootTries_ / 10000) % 100;
    rootModels = new CbcModel *[numberModels];
    bundle = new rootBundle[numberModels];
    int newSeed = randomSeed_;
    if (newSeed == 0) {
      double time = fabs(CoinGetTimeOfDay());
      while (time >= COIN_INT_MAX)
        time *= 0.5;
      newSeed = static_cast< unsigned int >(time);
    } else if (newSeed < 0) {
      newSeed = 123456789;
      OsiClpSolverInterface *clpSolver = dynamic_cast< OsiClpSolverInterface * >(solver_);
      if (clpSolver) {
        newSeed += clpSolver->getModelPtr()->randomNumberGenerator()->getSeed();
      }
    }
    CoinWarmStartBasis *basis = dynamic_cast< CoinWarmStartBasis * >(solver_->getEmptyWarmStart());
    for (int i = 0; i < numberModels; i++) {
      rootModels[i] = new CbcModel(*this);
      if ((moreSpecialOptions2_ & 4194304) != 0) {
        rootModels[i]->setCutoffIncrement(1.0e-5);
        rootModels[i]->setAllowableGap(0.0);
        rootModels[i]->setAllowableFractionGap(0.0);
      }
      // set flag so can do different tactics in different models
      rootModels[i]->setFastNodeDepth(1000000 + 1000 * numberModels + i);
      rootModels[i]->setNumberThreads(0);
      rootModels[i]->setMaximumNodes(otherOptions ? -1 : 0);
      rootModels[i]->setRandomSeed(newSeed + 10000000 * i);
      rootModels[i]->randomNumberGenerator()->setSeed(newSeed + 50000000 * i);
      rootModels[i]->setMultipleRootTries(0);
#ifdef CBC_NAMES_FOR_COMPARE
      OsiClpSolverInterface *solver = dynamic_cast< OsiClpSolverInterface * >(rootModels[i]->solver());
      ClpSimplex *simplex = solver->getModelPtr();
      simplex->setStrParam(ClpStrParam::ClpProbName, "");
#endif
#ifdef CBC_HAS_NAUTY
      rootModels[i]->zapSymmetry();
      rootModels[i]->moreSpecialOptions2_ &= ~(128 | 256); // off nauty
#endif
      // use seed
      rootModels[i]->setSpecialOptions((specialOptions_ | (4194304 | 8388608)) & ~(512 | 32768));
      rootModels[i]->setMoreSpecialOptions(moreSpecialOptions_ & (~(134217728 | 4194304)));
      // dual tightening may be bad because of degeneracy and random bases
      rootModels[i]->setMoreSpecialOptions(moreSpecialOptions_ | 1073741824);
      rootModels[i]->setMoreSpecialOptions2(moreSpecialOptions2_ & (~(128 | 256)));
      // also keep globalCuts_
      rootModels[i]->setMoreSpecialOptions2(moreSpecialOptions2_ | 16777216);
      rootModels[i]->solver_->setWarmStart(basis);
      OsiClpSolverInterface *clpSolver = dynamic_cast< OsiClpSolverInterface * >(rootModels[i]->solver_);
#define NEW_RANDOM_BASIS
#ifdef NEW_RANDOM_BASIS
      if (i == 0)
        continue;
#endif
      if (clpSolver) {
        ClpSimplex *simplex = clpSolver->getModelPtr();
        if (defaultHandler_)
          simplex->setDefaultMessageHandler();
        simplex->setRandomSeed(newSeed + 20000000 * i);
        simplex->allSlackBasis();
        int logLevel = simplex->logLevel();
        if (logLevel == 1)
          simplex->setLogLevel(0);
        if (i != 0) {
#ifdef NEW_RANDOM_BASIS
          int numberRows = simplex->numberRows();
          int throwOut = 20; // 2+numberRows/100;
          for (int iThrow = 0; iThrow < throwOut; iThrow++) {
            double random = simplex->randomNumberGenerator()->randomDouble();
            int iStart = static_cast< int >(random * numberRows);
            for (int j = iStart; j < numberRows; j++) {
              if (simplex->getRowStatus(j) != ClpSimplex::basic) {
                simplex->setRowStatus(j, ClpSimplex::basic);
                break;
              }
            }
          }
          clpSolver->setWarmStart(nullptr);
#else
          double random = simplex->randomNumberGenerator()->randomDouble();
          int bias = static_cast< int >(random * (numberIterations / 4));
          simplex->setMaximumIterations(numberIterations / 2 + bias);
          simplex->primal();
          simplex->setMaximumIterations(COIN_INT_MAX);
          simplex->dual();
#endif
        } else {
#ifndef NEW_RANDOM_BASIS
          simplex->primal();
#endif
        }
#ifdef NEW_RANDOM_BASIS
        simplex->setLogLevel(logLevel);
        clpSolver->setWarmStart(nullptr);
#endif
      }
      for (int j = 0; j < numberHeuristics_; j++)
        rootModels[i]->heuristic_[j]->setSeed(
          rootModels[i]->heuristic_[j]->getSeed() + 100000000 * i);
      for (int j = 0; j < numberCutGenerators_; j++)
        rootModels[i]->generator_[j]->generator()->refreshSolver(
          rootModels[i]->solver_);
    }
#ifdef CBC_EXPERIMENT_JJF
    if (numberModels > 1 && numberHeuristics_) {
      rootModels[0]->setMoreSpecialOptions(rootModels[0]->moreSpecialOptions() | 512);
    }
#endif
    delete basis;
    double bestSoFar = COIN_DBL_MAX;
#ifdef CBC_THREAD
    if (numberRootThreads == 1) {
#endif
      for (int iModel = 0; iModel < numberModels; iModel++) {
        bundle[iModel].model = rootModels[iModel];
        bundle[iModel].iModel = iModel;
        doRootCbcThread(bundle + iModel);
        double best = rootModels[iModel]->getMinimizationObjValue();
        if (best < bestSoFar) {
          bestSoFar = best;
          double useCutoff = rootModels[iModel]->getCutoff();
          for (int jModel = iModel + 1; jModel < numberModels; jModel++)
            rootModels[jModel]->setCutoff(useCutoff);
        }
        // see if solved at root node
        if (rootModels[iModel]->getMaximumNodes()) {
          feasible = false;
          break;
        }
      }
#ifdef CBC_THREAD
    } else {
      Coin_pthread_t *threadId = new Coin_pthread_t[numberRootThreads];
      for (int kModel = 0; kModel < numberModels; kModel += numberRootThreads) {
        bool finished = false;
        for (int iModel = kModel; iModel < std::min(numberModels, kModel + numberRootThreads); iModel++) {
          bundle[iModel].model = rootModels[iModel];
          bundle[iModel].iModel = iModel;
          pthread_create(&(threadId[iModel - kModel].thr), nullptr,
            doRootCbcThread,
            bundle + iModel);
        }
        // wait
        for (int iModel = kModel;
          iModel < std::min(numberModels, kModel + numberRootThreads);
          iModel++) {
          pthread_join(threadId[iModel - kModel].thr, nullptr);
        }
        // Find best objective
        for (int iModel = kModel; iModel < std::min(numberModels, kModel + numberRootThreads); iModel++) {
          double best = rootModels[iModel]->getMinimizationObjValue();
          if (best < bestSoFar) {
            bestSoFar = best;
            double useCutoff = rootModels[iModel]->getCutoff();
            int kkModel = std::min(numberModels, kModel + numberRootThreads);
            for (int jModel = kkModel; jModel < numberModels; jModel++)
              rootModels[jModel]->setCutoff(useCutoff);
          }
        }
        // see if solved at root node
        for (int iModel = kModel; iModel < std::min(numberModels, kModel + numberRootThreads); iModel++) {
          if (rootModels[iModel]->getMaximumNodes()) {
            finished = true;
          }
        }
        if (finished) {
          feasible = false;
          break;
        }
      }
      delete[] threadId;
    }
#endif
    // sort solutions
    int *which = new int[numberModels];
    double *value = new double[numberModels];
    int numberSolutions = 0;
    for (int iModel = 0; iModel < numberModels; iModel++) {
      rootModels[iModel]->setCutoff(1.0e50);
      if (rootModels[iModel]->bestSolution()) {
        which[numberSolutions] = iModel;
        value[numberSolutions++] = -rootModels[iModel]->getMinimizationObjValue();
      }
    }
    char general[100];
    rootTimeCpu = CoinCpuTime() - rootTimeCpu;
    if (numberRootThreads == 1)
      sprintf(general, "Multiple root solvers took a total of %.2f seconds\n",
        rootTimeCpu);
    else
      sprintf(
        general,
        "Multiple root solvers took a total of %.2f seconds (%.2f elapsed)\n",
        rootTimeCpu, CoinGetTimeOfDay() - startTimeRoot);
    messageHandler()->message(CBC_GENERAL, messages())
      << general << CoinMessageEol;
    CoinSort_2(value, value + numberSolutions, which);
    // to get name
    CbcHeuristicRINS dummyHeuristic;
    dummyHeuristic.setHeuristicName("Multiple root solvers");
    lastHeuristic_ = &dummyHeuristic;
    for (int i = 0; i < numberSolutions; i++) {
      double objValue = -value[i];
      setCutoff(1.0e50);
      int iModel = which[i];
      setBestSolution(CBC_ROUNDING, objValue,
        rootModels[iModel]->bestSolution());
    }
    lastHeuristic_ = nullptr;
    delete[] which;
    delete[] value;
  }
  // Do heuristics
  if (numberObjects_ && !rootModels)
    doHeuristicsAtRoot();
  if (solverCharacteristics_->solutionAddsCuts()) {
    // With some heuristics solver needs a resolve here
    solver_->resolve();
    if (!isProvenOptimal()) {
      solver_->initialSolve();
    }
  }
  // #define CBC_EARLY_RESTART
#ifdef CBC_EARLY_RESTART
  if (!parentModel_ && (specialOptions_ & 32768) != 0) {
    // Save copy of solver
    OsiSolverInterface *saveSolver = solver_->clone();
    double checkCutoffForRestart = 1.0e100;
    saveModel(saveSolver, &checkCutoffForRestart, &feasible);
  }
#endif
  /*
      Grepping through the code, it would appear that this is a command line
      debugging hook.  There's no obvious place in the code where this is set to
      a negative value.

      User hook, says John.
    */
  if (intParam_[CbcMaxNumNode] < 0 || numberSolutions_ >= getMaximumSolutions())
    eventHappened_ = true; // stop as fast as possible
  stoppedOnGap_ = false;
  // See if can stop on gap
  if (!lpStoppedOnTimeLimit(solver_, maximumSecondsReached()))
    bestPossibleObjective_ = solver_->getObjValue() * solver_->getObjSenseInCbc();
  if (canStopOnGap()) {
    if (bestPossibleObjective_ < getCutoff())
      stoppedOnGap_ = true;
    feasible = false;
    // eventHappened_=true; // stop as fast as possible
  }
  /*
      Set up for statistics collection, if requested. Standard values are
      documented in CbcModel.hpp. The magic number 100 will trigger a dump of
      CbcSimpleIntegerDynamicPseudoCost objects (no others). Looks like another
      command line debugging hook.
    */
  statistics_ = nullptr;
  // Do on switch
  if (doStatistics > 0 && doStatistics <= 100) {
    maximumStatistics_ = 10000;
    statistics_ = new CbcStatistics *[maximumStatistics_];
    memset(statistics_, 0, maximumStatistics_ * sizeof(CbcStatistics *));
  }
  // See if we can add integers
#ifdef CBC_HAS_NAUTY
#define MAX_NAUTY_PASS 2000
  int testOptions = moreSpecialOptions2_ & 1073741824;
  /* nauty switches off 128,256 - so bug - for now just if heavy
     as we can test for that */
  if (!parentModel_ && testOptions) {
    bool changed = true;
    int numberAdded = 0;
    int numberPasses = 0;
    moreSpecialOptions2_ &= ~1073741824;
    testOptions = moreSpecialOptions2_;
    int changeType = 0;
    OsiSolverInterface *solverOriginal = solver_;
    OsiSolverInterface *continuousSolver = continuousSolver_;
    continuousSolver_ = nullptr;
    int numberOriginalRows = solverOriginal->getNumRows();
    OsiSolverInterface *solver = solverOriginal->clone();
    solver_ = solver;
    while (changed) {
      changed = false;
      moreSpecialOptions2_ = testOptions;
      CbcSymmetry symmetryInfo;
      // symmetryInfo.setModel(&model);
      // for now strong is just on counts - use user option
      // int maxN=5000000;
      // OsiSolverInterface * solver = solver();
      symmetryInfo.setupSymmetry(this);
      int numberGenerators = symmetryInfo.getNtyInfo()->getNumGenerators();
      if (numberGenerators) {
        // symmetryInfo.Print_Orbits();
        int numberUsefulOrbits = symmetryInfo.numberUsefulOrbits();
        if (numberUsefulOrbits) {
          symmetryInfo.Compute_Symmetry();
          symmetryInfo.fillOrbits(/*true*/);
          const int *orbits = symmetryInfo.whichOrbit();
          int numberUsefulOrbits = symmetryInfo.numberUsefulOrbits();
          int *counts = new int[numberUsefulOrbits];
          memset(counts, 0, numberUsefulOrbits * sizeof(int));
          int numberColumns = solver_->getNumCols();
          int numberUseful = 0;
          if (changeType == 1) {
            // just 0-1
            for (int i = 0; i < numberColumns; i++) {
              int iOrbit = orbits[i];
              if (iOrbit >= 0) {
                if (solver_->isBinary(i)) {
                  counts[iOrbit]++;
                  numberUseful++;
                }
              }
            }
          } else if (changeType == 2) {
            // just integer
            for (int i = 0; i < numberColumns; i++) {
              int iOrbit = orbits[i];
              if (iOrbit >= 0) {
                if (solver_->isInteger(i)) {
                  counts[iOrbit]++;
                  numberUseful++;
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
              }
            }
          }
          int iOrbit = -1;
#define LONGEST 0
#if LONGEST
          // choose longest
          int maxOrbit = 0;
          for (int i = 0; i < numberUsefulOrbits; i++) {
            if (counts[i] > maxOrbit) {
              maxOrbit = counts[i];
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
          const double *solution = solver_->getColSolution();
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
            solver_->addRow(2, which, size, 0.0, COIN_DBL_MAX);
            numberAdded++;
#elif LONGEST == 1
            for (int i = 0; i < nIn - 1; i++) {
              solver_->addRow(2, which + i, size, 0.0, COIN_DBL_MAX);
              numberAdded++;
            }
#else
            for (int i = 0; i < nIn - 1; i++) {
              solver_->addRow(2, which, size, 0.0, COIN_DBL_MAX);
              which[1] = which[2 + i];
              numberAdded++;
            }
#endif
            numberPasses++;
            if (numberPasses < MAX_NAUTY_PASS)
              changed = true;
          }
          delete[] size;
          delete[] which;
        }
      }
    }
    // switch off
    moreSpecialOptions2_ &= ~(131072 | 262144);
    solver_ = solverOriginal;
    if (numberAdded) {
      char general[100];
      if (numberPasses < MAX_NAUTY_PASS)
        sprintf(general, "%d symmetry cuts added in %d passes", numberAdded,
          numberPasses);
      else
        sprintf(
          general,
          "%d symmetry cuts added in %d passes (maximum) - must be better way",
          numberAdded, numberPasses);
      messageHandler()->message(CBC_GENERAL, messages())
        << general << CoinMessageEol;
      // have to switch nauty off totally!
      moreSpecialOptions2_ &= ~(128 | 256);
    }
    continuousSolver_ = continuousSolver;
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
        globalCuts_.addCutIfNotDuplicate(rc);
      }
    }
    delete solver;
  }
#endif

  /*
      Do an initial round of cut generation for the root node. Depending on the
      type of underlying solver, we may want to do this even if the initial
     query to the objects indicates they're satisfied.

      solveWithCuts does the heavy lifting. It will iterate a
     generate/reoptimise loop (including reduced cost fixing) until no cuts are
     generated, the change in objective falls off,  or the limit on the number
     of rounds of cut generation is exceeded.

      At the end of all this, any cuts will be recorded in cuts and also
      installed in the solver's constraint system. We'll have reoptimised, and
      removed any slack cuts (numberOldActiveCuts_ and numberNewCuts_ have been
      adjusted accordingly).
    */
  int iObject;
  int numberUnsatisfied = 0;
  delete[] currentSolution_;
  currentSolution_ = new double[numberColumns];
  testSolution_ = currentSolution_;
  memcpy(currentSolution_, solver_->getColSolution(),
    numberColumns * sizeof(double));
  // point to useful information
  OsiBranchingInformation usefulInfo = usefulInformation();

  for (iObject = 0; iObject < numberObjects_; iObject++) {
    double infeasibility = object_[iObject]->checkInfeasibility(&usefulInfo);
    if (infeasibility)
      numberUnsatisfied++;
  }
  if (!numberUnsatisfied && (moreSpecialOptions2_ & 65536) != 0) {
    // lazy constraints - see if OK
    if (!reallyValid(&cuts))
      numberUnsatisfied = 1;
  }
  // replace solverType
  double *tightBounds = nullptr;
  if (solverCharacteristics_->tryCuts()) {

    if (numberUnsatisfied) {
      // User event
      if (!eventHappened_ && feasible) {
        if (rootModels) {
          // for fixings
          int numberColumns = solver_->getNumCols();
          tightBounds = new double[2 * numberColumns];
          {
            const double *lower = solver_->getColLower();
            const double *upper = solver_->getColUpper();
            for (int i = 0; i < numberColumns; i++) {
              tightBounds[2 * i + 0] = lower[i];
              tightBounds[2 * i + 1] = upper[i];
            }
          }
          int numberModels = multipleRootTries_ % 100;
          const OsiSolverInterface **solvers = new const OsiSolverInterface *[numberModels];
          int numberRows = continuousSolver_->getNumRows();
          int maxCuts = 0;
          for (int i = 0; i < numberModels; i++) {
            solvers[i] = rootModels[i]->solver();
            const double *lower = solvers[i]->getColLower();
            const double *upper = solvers[i]->getColUpper();
            for (int j = 0; j < numberColumns; j++) {
              tightBounds[2 * j + 0] = std::max(lower[j], tightBounds[2 * j + 0]);
              tightBounds[2 * j + 1] = std::min(upper[j], tightBounds[2 * j + 1]);
            }
            int numberRows2 = solvers[i]->getNumRows();
            assert(numberRows2 >= numberRows);
            maxCuts += numberRows2 - numberRows;
            // accumulate statistics
            for (int j = 0; j < numberCutGenerators_; j++) {
              generator_[j]->addStatistics(rootModels[i]->cutGenerator(j));
            }
          }
          for (int j = 0; j < numberCutGenerators_; j++) {
            generator_[j]->scaleBackStatistics(numberModels);
          }
          // CbcRowCuts rowCut(maxCuts);
          const OsiRowCutDebugger *debugger = nullptr;
          if ((specialOptions_ & 1) != 0)
            debugger = solver_->getRowCutDebugger();
          for (int iModel = 0; iModel < numberModels; iModel++) {
            int numberRows2 = solvers[iModel]->getNumRows();
            const CoinPackedMatrix *rowCopy = solvers[iModel]->getMatrixByRow();
            const int *rowLength = rowCopy->getVectorLengths();
            const double *elements = rowCopy->getElements();
            const int *column = rowCopy->getIndices();
            const CoinBigIndex *rowStart = rowCopy->getVectorStarts();
            const double *rowLower = solvers[iModel]->getRowLower();
            const double *rowUpper = solvers[iModel]->getRowUpper();
            for (int iRow = numberRows; iRow < numberRows2; iRow++) {
              OsiRowCut rc;
              rc.setLb(rowLower[iRow]);
              rc.setUb(rowUpper[iRow]);
              CoinBigIndex start = rowStart[iRow];
              rc.setRow(rowLength[iRow], column + start, elements + start,
                false);
#ifdef CHECK_KNOWN_SOLUTION
              if (debugger)
                CoinAssert(!debugger->invalidCut(rc));
#endif
              globalCuts_.addCutIfNotDuplicate(rc);
            }

            // add in global cuts from root model
            {
              CbcRowCuts *rootGlobalCuts = rootModels[iModel]->globalCuts();
              int numberCuts = rootGlobalCuts->sizeRowCuts();
              for (int i = 0; i < numberCuts; i++) {
                OsiRowCut2 *cut = rootGlobalCuts->cut(i);
                int returnCode = globalCuts_.addCutIfNotDuplicate(*cut);
                if (!returnCode)
                  maxCuts++;
              }
            }
            // int cutsAdded=globalCuts_.numberCuts()-numberCuts;
            // numberCuts += cutsAdded;
            // printf("Model %d gave %d cuts (out of %d possible)\n",
            //	   iModel,cutsAdded,numberRows2-numberRows);
          }
          // normally replace global cuts
          // if (!globalCuts_.())
          // globalCuts_=rowCutrowCut.addCuts(globalCuts_);
          // rowCut.addCuts(globalCuts_);
          int nTightened = 0;
          assert(feasible);
          {
            double tolerance = 1.0e-5;
            const double *lower = solver_->getColLower();
            const double *upper = solver_->getColUpper();
            for (int i = 0; i < numberColumns; i++) {
              if (tightBounds[2 * i + 0] > tightBounds[2 * i + 1] + 1.0e-9) {
                feasible = false;
                char general[200];
                sprintf(general,
                  "Solvers give infeasible bounds on %d %g,%g was %g,%g "
                  "- search finished\n",
                  i, tightBounds[2 * i + 0], tightBounds[2 * i + 1],
                  lower[i], upper[i]);
                messageHandler()->message(CBC_GENERAL, messages())
                  << general << CoinMessageEol;
                break;
              }
              double oldLower = lower[i];
              double oldUpper = upper[i];
              if (tightBounds[2 * i + 0] > oldLower + tolerance) {
                nTightened++;
                solver_->setColLower(i, tightBounds[2 * i + 0]);
              }
              if (tightBounds[2 * i + 1] < oldUpper - tolerance) {
                nTightened++;
                solver_->setColUpper(i, tightBounds[2 * i + 1]);
              }
            }
          }
          delete[] tightBounds;
          tightBounds = nullptr;
          char printBuffer[200];
          sprintf(printBuffer,
            "%d solvers added %d different cuts out of pool of %d",
            numberModels, globalCuts_.sizeRowCuts(), maxCuts);
          messageHandler()->message(CBC_GENERAL, messages())
            << printBuffer << CoinMessageEol;
          if (nTightened) {
            sprintf(printBuffer, "%d bounds were tightened", nTightened);
            messageHandler()->message(CBC_GENERAL, messages())
              << printBuffer << CoinMessageEol;
          }
          delete[] solvers;
        }
        if (!parentModel_ && (moreSpecialOptions_ & 67108864) != 0) {
          // load cuts from file
          FILE *fp = fopen("global.cuts", "rb");
          if (fp) {
            size_t nRead;
            int numberColumns = solver_->getNumCols();
            int numCols;
            nRead = fread(&numCols, sizeof(int), 1, fp);
            if (nRead != 1)
              throw("Error in fread");
            if (numberColumns != numCols) {
              printf("Mismatch on columns %d %d\n", numberColumns, numCols);
              fclose(fp);
            } else {
              // If rootModel just do some
              double threshold = -1.0;
              if (!multipleRootTries_)
                threshold = 0.5;
              int initialCuts = 0;
              int initialGlobal = globalCuts_.sizeRowCuts();
              double *elements = new double[numberColumns + 2];
              int *indices = new int[numberColumns];
              int numberEntries = 1;
              while (numberEntries > 0) {
                nRead = fread(&numberEntries, sizeof(int), 1, fp);
                if (nRead != 1)
                  throw("Error in fread");
                double randomNumber = randomNumberGenerator_.randomDouble();
                if (numberEntries > 0) {
                  initialCuts++;
                  nRead = fread(elements, sizeof(double), numberEntries + 2, fp);
                  if (nRead != static_cast< size_t >(numberEntries + 2))
                    throw("Error in fread");
                  nRead = fread(indices, sizeof(int), numberEntries, fp);
                  if (nRead != static_cast< size_t >(numberEntries))
                    throw("Error in fread");
                  if (randomNumber > threshold) {
                    OsiRowCut rc;
                    rc.setLb(elements[numberEntries]);
                    rc.setUb(elements[numberEntries + 1]);
                    rc.setRow(numberEntries, indices, elements, false);
                    rc.setGloballyValidAsInteger(2);
                    globalCuts_.addCutIfNotDuplicate(rc);
                  }
                }
              }
              fclose(fp);
              // fixes
              int nTightened = 0;
              fp = fopen("global.fix", "rb");
              if (fp) {
                nRead = fread(indices, sizeof(int), 2, fp);
                if (nRead != 2)
                  throw("Error in fread");
                if (numberColumns != indices[0]) {
                  printf("Mismatch on columns %d %d\n", numberColumns,
                    indices[0]);
                } else {
                  indices[0] = 1;
                  while (indices[0] >= 0) {
                    nRead = fread(indices, sizeof(int), 2, fp);
                    if (nRead != 2)
                      throw("Error in fread");
                    int iColumn = indices[0];
                    if (iColumn >= 0) {
                      nTightened++;
                      nRead = fread(elements, sizeof(double), 4, fp);
                      if (nRead != 4)
                        throw("Error in fread");
                      solver_->setColLower(iColumn, elements[0]);
                      solver_->setColUpper(iColumn, elements[1]);
                    }
                  }
                }
              }
              if (fp)
                fclose(fp);
              char printBuffer[200];
              sprintf(printBuffer,
                "%d cuts read in of which %d were unique, %d bounds "
                "tightened",
                initialCuts, globalCuts_.sizeRowCuts() - initialGlobal,
                nTightened);
              messageHandler()->message(CBC_GENERAL, messages())
                << printBuffer << CoinMessageEol;
              delete[] elements;
              delete[] indices;
            }
          }
        }
        if (feasible) {
          feasible = solveWithCuts(cuts, maximumCutPassesAtRoot_, nullptr);
        }
        if (multipleRootTries_ && (moreSpecialOptions_ & 134217728) != 0) {
          FILE *fp = nullptr;
          size_t nRead;
          int numberColumns = solver_->getNumCols();
          int initialCuts = 0;
          if ((moreSpecialOptions_ & 134217728) != 0) {
            // append so go down to end
            fp = fopen("global.cuts", "r+b");
            if (fp) {
              int numCols;
              nRead = fread(&numCols, sizeof(int), 1, fp);
              if (nRead != 1)
                throw("Error in fread");
              if (numberColumns != numCols) {
                printf("Mismatch on columns %d %d\n", numberColumns, numCols);
                fclose(fp);
                fp = nullptr;
              }
            }
          }
          double *elements = new double[numberColumns + 2];
          int *indices = new int[numberColumns];
          if (fp) {
            int numberEntries = 1;
            while (numberEntries > 0) {
              fpos_t position;
              fgetpos(fp, &position);
              nRead = fread(&numberEntries, sizeof(int), 1, fp);
              if (nRead != 1)
                throw("Error in fread");
              if (numberEntries > 0) {
                initialCuts++;
                nRead = fread(elements, sizeof(double), numberEntries + 2, fp);
                if (nRead != static_cast< size_t >(numberEntries + 2))
                  throw("Error in fread");
                nRead = fread(indices, sizeof(int), numberEntries, fp);
                if (nRead != static_cast< size_t >(numberEntries))
                  throw("Error in fread");
              } else {
                // end
                fsetpos(fp, &position);
              }
            }
          } else {
            fp = fopen("global.cuts", "wb");
            size_t nWrite;
            nWrite = fwrite(&numberColumns, sizeof(int), 1, fp);
            if (nWrite != 1)
              throw("Error in fwrite");
          }
          size_t nWrite;
          // now append binding cuts
          int numberC = continuousSolver_->getNumRows();
          int numberRows = solver_->getNumRows();
          printf("Saving %d cuts (up from %d)\n",
            initialCuts + numberRows - numberC, initialCuts);
          const double *rowLower = solver_->getRowLower();
          const double *rowUpper = solver_->getRowUpper();
          // Row copy
          CoinPackedMatrix matrixByRow(*solver_->getMatrixByRow());
          const double *elementByRow = matrixByRow.getElements();
          const int *column = matrixByRow.getIndices();
          const CoinBigIndex *rowStart = matrixByRow.getVectorStarts();
          const int *rowLength = matrixByRow.getVectorLengths();
          for (int iRow = numberC; iRow < numberRows; iRow++) {
            int n = rowLength[iRow];
            assert(n);
            CoinBigIndex start = rowStart[iRow];
            memcpy(elements, elementByRow + start, n * sizeof(double));
            memcpy(indices, column + start, n * sizeof(int));
            elements[n] = rowLower[iRow];
            elements[n + 1] = rowUpper[iRow];
            nWrite = fwrite(&n, sizeof(int), 1, fp);
            if (nWrite != 1)
              throw("Error in fwrite");
            nWrite = fwrite(elements, sizeof(double), n + 2, fp);
            if (nWrite != static_cast< size_t >(n + 2))
              throw("Error in fwrite");
            nWrite = fwrite(indices, sizeof(int), n, fp);
            if (nWrite != static_cast< size_t >(n))
              throw("Error in fwrite");
          }
          // eof marker
          int eofMarker = -1;
          nWrite = fwrite(&eofMarker, sizeof(int), 1, fp);
          if (nWrite != 1)
            throw("Error in fwrite");
          fclose(fp);
          // do tighter bounds (? later extra to original columns)
          int nTightened = 0;
          const double *lower = solver_->getColLower();
          const double *upper = solver_->getColUpper();
          const double *originalLower = continuousSolver_->getColLower();
          const double *originalUpper = continuousSolver_->getColUpper();
          double tolerance = 1.0e-5;
          for (int i = 0; i < numberColumns; i++) {
            if (lower[i] > originalLower[i] + tolerance) {
              nTightened++;
            }
            if (upper[i] < originalUpper[i] - tolerance) {
              nTightened++;
            }
          }
          if (nTightened) {
            fp = fopen("global.fix", "wb");
            size_t nWrite;
            indices[0] = numberColumns;
            if (originalColumns_)
              indices[1] = COIN_INT_MAX;
            else
              indices[1] = -1;
            nWrite = fwrite(indices, sizeof(int), 2, fp);
            if (nWrite != 2)
              throw("Error in fwrite");
            for (int i = 0; i < numberColumns; i++) {
              int nTightened = 0;
              if (lower[i] > originalLower[i] + tolerance) {
                nTightened++;
              }
              if (upper[i] < originalUpper[i] - tolerance) {
                nTightened++;
              }
              if (nTightened) {
                indices[0] = i;
                if (originalColumns_)
                  indices[1] = originalColumns_[i];
                elements[0] = lower[i];
                elements[1] = upper[i];
                elements[2] = originalLower[i];
                elements[3] = originalUpper[i];
                nWrite = fwrite(indices, sizeof(int), 2, fp);
                if (nWrite != 2)
                  throw("Error in fwrite");
                nWrite = fwrite(elements, sizeof(double), 4, fp);
                if (nWrite != 4)
                  throw("Error in fwrite");
              }
            }
            // eof marker
            indices[0] = -1;
            nWrite = fwrite(indices, sizeof(int), 2, fp);
            if (nWrite != 2)
              throw("Error in fwrite");
            fclose(fp);
          }
          delete[] elements;
          delete[] indices;
        }
        if ((specialOptions_ & 524288) != 0 && !parentModel_ && storedRowCuts_) {
          if (feasible) {
            /* pick up stuff and try again
                        add cuts, maybe keep around
                        do best solution and if so new heuristics
                        obviously tighten bounds
                        */
            // A and B probably done on entry
            // A) tight bounds on integer variables
            const double *lower = solver_->getColLower();
            const double *upper = solver_->getColUpper();
            const double *tightLower = storedRowCuts_->tightLower();
            const double *tightUpper = storedRowCuts_->tightUpper();
            int nTightened = 0;
            for (int i = 0; i < numberIntegers_; i++) {
              int iColumn = integerVariable_[i];
              if (tightLower[iColumn] > lower[iColumn]) {
                nTightened++;
                solver_->setColLower(iColumn, tightLower[iColumn]);
              }
              if (tightUpper[iColumn] < upper[iColumn]) {
                nTightened++;
                solver_->setColUpper(iColumn, tightUpper[iColumn]);
              }
            }
            if (nTightened)
              COIN_DETAIL_PRINT(
                printf("%d tightened by alternate cuts\n", nTightened));
            if (storedRowCuts_->bestObjective() < bestObjective_) {
              // B) best solution
              double objValue = storedRowCuts_->bestObjective();
              setBestSolution(CBC_SOLUTION, objValue,
                storedRowCuts_->bestSolution());
              // Do heuristics
              // Allow RINS
              for (int i = 0; i < numberHeuristics_; i++) {
                CbcHeuristicRINS *rins = dynamic_cast< CbcHeuristicRINS * >(heuristic_[i]);
                if (rins) {
                  rins->setLastNode(-100);
                }
              }
              doHeuristicsAtRoot();
            }
            addCutGenerator(storedRowCuts_, -99, "Stored from previous run", true,
              false, false, -200);
            // Set cuts as active
            delete[] addedCuts_;
            maximumNumberCuts_ = cuts.sizeRowCuts();
            if (maximumNumberCuts_) {
              addedCuts_ = new CbcCountRowCut *[maximumNumberCuts_];
            } else {
              addedCuts_ = nullptr;
            }
            for (int i = 0; i < maximumNumberCuts_; i++)
              addedCuts_[i] = new CbcCountRowCut(*cuts.rowCutPtr(i), nullptr, -1, -1, 2);
            COIN_DETAIL_PRINT(printf("size %d\n", cuts.sizeRowCuts()));
            cuts = OsiCuts();
            currentNumberCuts_ = maximumNumberCuts_;
            feasible = solveWithCuts(cuts, maximumCutPassesAtRoot_, nullptr);
            for (int i = 0; i < maximumNumberCuts_; i++)
              delete addedCuts_[i];
          }
          delete storedRowCuts_;
          storedRowCuts_ = nullptr;
        }
      } else {
        feasible = false;
      }
    } else if (solverCharacteristics_->solutionAddsCuts() || solverCharacteristics_->alwaysTryCutsAtRootNode()) {
      // may generate cuts and turn the solution
      // to an infeasible one
      feasible = solveWithCuts(cuts, 2, nullptr);
    }
  }
  if (rootModels) {
    int numberModels = multipleRootTries_ % 100;
    for (int i = 0; i < numberModels; i++)
      delete rootModels[i];
    delete[] rootModels;
    delete[] bundle;
  }
  // check extra info on feasibility
  if (!solverCharacteristics_->mipFeasible())
    feasible = false;
  // If max nodes==0 - don't do strong branching
  if (!getMaximumNodes()) {
    if (feasible)
      feasible = false;
    else
      setMaximumNodes(1); // allow to stop on success
  }
  topOfTree_ = nullptr;
#ifdef CLP_RESOLVE
  if ((moreSpecialOptions_ & 2097152) != 0 && !parentModel_ && feasible) {
    OsiClpSolverInterface *clpSolver = dynamic_cast< OsiClpSolverInterface * >(solver_);
    if (clpSolver)
      resolveClp(clpSolver, 0);
  }
#endif
  // make cut generators less aggressive
  for (iCutGenerator = 0; iCutGenerator < numberCutGenerators_;
    iCutGenerator++) {
    CglCutGenerator *generator = generator_[iCutGenerator]->generator();
    generator->setAggressiveness(generator->getAggressiveness() - 100);
  }
  currentNumberCuts_ = numberNewCuts_;
  if (solverCharacteristics_->solutionAddsCuts()) {
    // With some heuristics solver needs a resolve here (don't know if this is
    // bug in heuristics)
    solver_->resolve();
    if (!isProvenOptimal()) {
      solver_->initialSolve();
    }
  }
  // See if can stop on gap. If the time limit cut the last root resolve
  // short, keep the bound solveWithCuts recorded from the last LP it solved.
  if (!lpStoppedOnTimeLimit(solver_, maximumSecondsReached()))
    bestPossibleObjective_ = solver_->getObjValue() * solver_->getObjSenseInCbc();
  if (canStopOnGap()) {
    if (bestPossibleObjective_ < getCutoff())
      stoppedOnGap_ = true;
    feasible = false;
  }
  // User event
  if (eventHappened_)
    feasible = false;
#if defined(CBC_HAS_OSICLP) && defined(CBC_HAS_OSICPX) && defined(CBC_HAS_CPLEX)
  /*
      This is the notion of using Cbc stuff to get going, then calling cplex to
      finish off.
    */
  if (feasible && (specialOptions_ & 16384) != 0 && fastNodeDepth_ == -2 && !parentModel_) {
    // Use Cplex to do search!
    double time1 = CoinCpuTime();
    OsiClpSolverInterface *clpSolver = dynamic_cast< OsiClpSolverInterface * >(solver_);
    OsiCpxSolverInterface cpxSolver;
    double direction = clpSolver->getObjSenseInCbc();
    cpxSolver.setObjSense(direction);
    // load up cplex
    const CoinPackedMatrix *matrix = continuousSolver_->getMatrixByCol();
    const double *rowLower = continuousSolver_->getRowLower();
    const double *rowUpper = continuousSolver_->getRowUpper();
    const double *columnLower = continuousSolver_->getColLower();
    const double *columnUpper = continuousSolver_->getColUpper();
    const double *objective = continuousSolver_->getObjCoefficients();
    cpxSolver.loadProblem(*matrix, columnLower, columnUpper, objective,
      rowLower, rowUpper);
    double *setSol = new double[numberIntegers_];
    int *setVar = new int[numberIntegers_];
    // cplex doesn't know about objective offset
    double offset = clpSolver->getModelPtr()->objectiveOffset();
    for (int i = 0; i < numberIntegers_; i++) {
      int iColumn = integerVariable_[i];
      cpxSolver.setInteger(iColumn);
      if (bestSolution_) {
        setSol[i] = bestSolution_[iColumn];
        setVar[i] = iColumn;
      }
    }
    CPXENVptr env = cpxSolver.getEnvironmentPtr();
    CPXLPptr lpPtr = cpxSolver.getLpPtr(OsiCpxSolverInterface::KEEPCACHED_ALL);
    cpxSolver.switchToMIP();
    if (bestSolution_) {
      int zero = 0;
      CPXaddmipstarts(env, lpPtr, 1, numberIntegers_, &zero, setVar, setSol,
        nullptr, nullptr);
    }
    if (getCutoff() < 1.0e50) {
      double useCutoff = getCutoff() + offset;
      if (bestObjective_ < 1.0e50)
        useCutoff = bestObjective_ + offset + 1.0e-7;
      cpxSolver.setDblParam(OsiDualObjectiveLimit, useCutoff * direction);
      if (direction > 0.0)
        CPXsetdblparam(env, CPX_PARAM_CUTUP, useCutoff); // min
      else
        CPXsetdblparam(env, CPX_PARAM_CUTLO, useCutoff); // max
    }
    CPXsetdblparam(env, CPX_PARAM_EPGAP, dblParam_[CbcAllowableFractionGap]);
    delete[] setSol;
    delete[] setVar;
    char printBuffer[200];
    if (offset) {
      sprintf(printBuffer, "Add %g to all Cplex messages for true objective",
        -offset);
      messageHandler()->message(CBC_GENERAL, messages())
        << printBuffer << CoinMessageEol;
      cpxSolver.setDblParam(OsiObjOffset, offset);
    }
    cpxSolver.branchAndBound();
    double timeTaken = CoinCpuTime() - time1;
    sprintf(printBuffer, "Cplex took %g seconds", timeTaken);
    messageHandler()->message(CBC_GENERAL, messages())
      << printBuffer << CoinMessageEol;
    numberExtraNodes_ = CPXgetnodecnt(env, lpPtr);
    numberExtraIterations_ = CPXgetmipitcnt(env, lpPtr);
    double value = cpxSolver.getObjValue() * direction;
    if (cpxSolver.isProvenOptimal() && value <= getCutoff()) {
      feasible = true;
      clpSolver->setWarmStart(nullptr);
      // try and do solution
      double *newSolution = CoinCopyOfArray(cpxSolver.getColSolution(), getNumCols());
      setBestSolution(CBC_STRONGSOL, value, newSolution);
      delete[] newSolution;
    }
    feasible = false;
  }
#endif
#ifdef CBC_TRY_SCIP
  if (feasible && (specialOptions_ & 16384) != 0 && !parentModel_) {
    int tryScip(CbcModel * model, int type);
    // Use Scip to do search!
    // if 27 bit (134217728) - use continuousSolver
    int useCurrent = (specialOptions_ & 134217728) ? 0 : 1;
    lastHeuristic_ = nullptr;
    status_ = tryScip(this, useCurrent);
    feasible = false;
  }
#endif
  if (!parentModel_ && (moreSpecialOptions_ & 268435456) != 0) {
    // try idiotic idea
    CbcObject *obj = new CbcIdiotBranch(this);
    obj->setPriority(1); // temp
    addObjects(1, &obj);
    delete obj;
  }

  /*
      A hook to use clp to quickly explore some part of the tree.
    */
  if (fastNodeDepth_ == 1000 &&
    /*!parentModel_*/ (specialOptions_ & 2048) == 0) {
    fastNodeDepth_ = -1;
    CbcObject *obj = new CbcFollowOn(this);
    obj->setPriority(1);
    addObjects(1, &obj);
    delete obj;
  }
  int saveNumberSolves = numberSolves_;
  cbc_node_count saveNumberIterations = numberIterations_;
  if ((fastNodeDepth_ >= 0 || (moreSpecialOptions_ & 33554432) != 0) &&
    /*!parentModel_*/ (specialOptions_ & 2048) == 0) {
    // add in a general depth object doClp
    int type = (fastNodeDepth_ <= 100 || fastNodeDepth_ > 1000000) ? fastNodeDepth_ : -(fastNodeDepth_ - 100);
    if ((moreSpecialOptions_ & 33554432) != 0)
      type = 12;
    else
      fastNodeDepth_ += 1000000; // mark as done
    CbcObject *obj = new CbcGeneralDepth(this, type);
    addObjects(1, &obj);
    delete obj;
    // fake number of objects
    numberObjects_--;
    if (parallelMode() < -1 || true) {
      // But make sure position is correct
      OsiObject *obj2 = object_[numberObjects_];
      obj = dynamic_cast< CbcObject * >(obj2);
      assert(obj);
      obj->setPosition(numberObjects_);
    }
  }
#ifdef NO_CRUNCH
  if (true) {
    OsiClpSolverInterface *clpSolver = dynamic_cast< OsiClpSolverInterface * >(solver_);
    if (clpSolver && !parentModel_) {
      ClpSimplex *clpSimplex = clpSolver->getModelPtr();
      clpSimplex->setSpecialOptions(clpSimplex->specialOptions() | 131072);
      // clpSimplex->startPermanentArrays();
      clpSimplex->setPersistenceFlag(2);
    }
  }
#endif
  // Save copy of solver
  OsiSolverInterface *saveSolver = nullptr;
  if (!parentModel_ && (specialOptions_ & (512 + 32768)) != 0)
    saveSolver = solver_->clone();
  else if (parentModel_ && !(specialOptions_ & 2048) && (specialOptions_ & (512 + 32768)) == 512)
    saveSolver = solver_->clone();
  double checkCutoffForRestart = 1.0e100;
  saveModel(saveSolver, &checkCutoffForRestart, &feasible);
  if ((specialOptions_ & 262144) != 0 && !parentModel_) {
    // Save stuff and return!
    storedRowCuts_->saveStuff(bestObjective_, bestSolution_,
      solver_->getColLower(), solver_->getColUpper());
    delete[] lowerBefore;
    delete[] upperBefore;
    delete saveSolver;
    if (flipObjective)
      flipModel();
    return;
  }
  /*
      We've taken the continuous relaxation as far as we can. Time to branch.
      The first order of business is to actually create a node. chooseBranch
      currently uses strong branching to evaluate branch object candidates,
      unless forced back to simple branching. If chooseBranch concludes that a
      branching candidate is monotone (anyAction == -1) or infeasible (anyAction
      == -2) when forced to integer values, it returns here immediately.

      Monotone variables trigger a call to resolve(). If the problem remains
      feasible, try again to choose a branching variable. At the end of the
     loop, resolved == true indicates that some variables were fixed.

      Loss of feasibility will result in the deletion of newNode.
    */
  bool resolved = false;
  CbcNode *newNode = nullptr;
  double rootObjectiveValue = solver_->getObjValue();
  if (!parentModel_) {
    const double threshold = getDblParam(CbcKnapsackConflictMinRootGain);
    const double rootBound = rootObjectiveValue * solver_->getObjSenseInCbc();
    const bool usableBounds = feasible && !maximumSecondsReached()
      && std::isfinite(originalContinuousObjective_) && std::isfinite(rootBound)
      && std::fabs(originalContinuousObjective_) < 1.0e50 && std::fabs(rootBound) < 1.0e50;
    const double gain = rootBound - originalContinuousObjective_;
    const bool disableConflict = threshold > 0.0 && usableBounds
      && gain < threshold * std::max(1.0, std::fabs(originalContinuousObjective_));
    for (int i = 0; i < numberCutGenerators_; ++i) {
      CglKnapsackCover *knapsack = dynamic_cast< CglKnapsackCover * >(generator_[i]->generator());
      if (knapsack) {
        knapsack->setConflictTreeSuppressed(disableConflict);
        if (threshold > 0.0 && knapsack->getConflictMode() && messageHandler()->logLevel() >= 1) {
          if (usableBounds) {
            char general[256];
            std::snprintf(general, sizeof(general), "Knapsack conflict tree safeguard: initial %.12g, root %.12g, relative gain %.6g, threshold %.6g: %s",
              originalContinuousObjective_, rootBound,
              gain / std::max(1.0, std::fabs(originalContinuousObjective_)), threshold,
              disableConflict ? "disabled" : "enabled");
            messageHandler()->message(CBC_GENERAL, messages()) << general << CoinMessageEol;
          } else {
            messageHandler()->message(CBC_GENERAL, messages())
              << "Knapsack conflict tree safeguard: root bound unavailable; left enabled" << CoinMessageEol;
          }
        }
      }
    }
  }
  numberFixedAtRoot_ = 0;
  numberFixedNow_ = 0;
  // NOTE: cut generators used to have their timing() flag switched off here
  // ("switch off timing in cut generators"), right after the root LP solve
  // and before any cut generation (root or tree-search) actually ran. Since
  // it was never turned back on, CbcCutGenerator::timeInCutGenerator() (and
  // therefore CbcSolverStatistics's cut_time/per-generator time fields, used
  // by -writeStatistics) always reported exactly 0 for every run -- the vast
  // majority of cut-generation time (spent in the tree search, not just the
  // root) was silently never measured. Timing is left on for the whole
  // search now so this data is actually meaningful.
#ifdef CBC_MORE_USE_GLOBAL_CUTS
  // sort global cuts
  if ((specialOptions_ & 2048) == 0) {
    CbcRowCuts newGlobal;
    int numberCuts = globalCuts_.sizeRowCuts();
    const double *lower = solver_->getColLower();
    const double *upper = solver_->getColUpper();
    int nTwo = 0;
    for (int i = 0; i < numberCuts; i++) {
      OsiRowCut *cut = globalCuts_.cut(i);
      if (cut->row().getNumElements() == 2) {
        nTwo++;
        newGlobal.addCutIfNotDuplicate(*cut);
      }
    }
    if (nTwo) {
#ifdef CBC_MORE_PRINTING
      printf("%d two element global cuts\n", nTwo);
#endif
      for (int i = 0; i < numberCuts; i++) {
        OsiRowCut *cut = globalCuts_.cut(i);
        if (cut->row().getNumElements() != 2)
          newGlobal.addCutIfNotDuplicate(*cut);
      }
      globalCuts_ = newGlobal;
    }
  }
#endif
  if (!parentModel_ && (moreSpecialOptions2_ & 2) != 0) {
    OsiClpSolverInterface *clpSolver = dynamic_cast< OsiClpSolverInterface * >(solver_);
    if (clpSolver) {
      if (getCutoff() > 1.0e20) {
        printf("Zapping costs\n");
        int numberColumns = solver_->getNumCols();
        double *zeroCost = new double[numberColumns];
        // could make small random
        memset(zeroCost, 0, numberColumns * sizeof(double));
        solver_->setObjective(zeroCost);
        double objValue = solver_->getObjValue();
        solver_->setDblParam(OsiObjOffset, -objValue);
        clpSolver->getModelPtr()->setObjectiveValue(objValue);
        delete[] zeroCost;
      } else {
        moreSpecialOptions2_ &= ~2;
      }
    } else {
      moreSpecialOptions2_ &= ~2;
    }
  }
  int numberIterationsAtContinuous = numberIterations_;
  // solverCharacteristics_->setSolver(solver_);
  const OsiClpSolverInterface *rootClpSolver = dynamic_cast< const OsiClpSolverInterface * >(solver_);
  // Purging basic-slack cuts without a resolve invalidates Clp's status (-1),
  // even when the root was fathomed normally. This is not an abandoned solve.
  const bool rootResolveAbandoned = solver_->isAbandoned()
    && (!rootClpSolver || rootClpSolver->getModelPtr()->status() != -1);
  if (!feasible && (rootResolveAbandoned || resolveHitTimeLimit(solver_) || maximumSecondsReached())) {
    // Root cut generation (solveWithCuts(), possibly several calls above)
    // concluded "infeasible" purely because some LP resolve along the way
    // was abandoned (numerical difficulties) or cut short by the remaining
    // time budget -- not because infeasibility was actually proven. Report
    // this honestly as "stopped", matching the equivalent guard just above
    // for the very first root resolve. Without this, falling through with
    // status_/secondaryStatus_ still at their defaults would make
    // isProvenInfeasible() (which only checks bestObjective_ >= 1e30 and
    // status_==0) wrongly report the whole problem as proven infeasible.
    handler_->message(CBC_MAXTIME, messages_) << CoinMessageEol;
    secondaryStatus_ = 4;
    status_ = 1;
  }
  if (feasible) {
    // mark all cuts as globally valid
    int numberCuts = cuts.sizeRowCuts();
    resizeWhichGenerator(0, numberCuts);
    for (int i = 0; i < numberCuts; i++) {
      cuts.rowCutPtr(i)->setGloballyValid();
      whichGenerator_[i] = 20000 + (whichGenerator_[i] % 10000);
    }
#define HOTSTART -1
#if HOTSTART < 0
    if (bestSolution_ && !parentModel_ && !hotstartSolution_ && (moreSpecialOptions_ & 1024) != 0 && (specialOptions_ & 2048) == 0) {
      // Set priorities so only branch on ones we need to
      // use djs and see if only few branches needed
#ifndef NDEBUG
      double integerTolerance = getIntegerTolerance();
#endif
      int possible = 3;
      const double *saveLower = continuousSolver_->getColLower();
      const double *saveUpper = continuousSolver_->getColUpper();
      for (int i = 0; i < numberObjects_; i++) {
        const CbcSimpleInteger *thisOne = dynamic_cast< const CbcSimpleInteger * >(object_[i]);
        if (thisOne) {
          int iColumn = thisOne->columnNumber();
          if (saveUpper[iColumn] > saveLower[iColumn] + 1.5) {
            possible &= 1;
            break;
          }
        } else {
          possible = 0;
          break;
        }
      }
      int numberColumns = solver_->getNumCols();
      if (possible == 3) {
        OsiSolverInterface *solver = continuousSolver_->clone();
        for (int iColumn = 0; iColumn < numberColumns; iColumn++) {
          double value = bestSolution_[iColumn];
          value = std::max(value, saveLower[iColumn]);
          value = std::min(value, saveUpper[iColumn]);
          value = floor(value + 0.5);
          if (solver->isInteger(iColumn)) {
            solver->setColLower(iColumn, value);
            solver->setColUpper(iColumn, value);
          }
        }
        solver->setHintParam(OsiDoDualInResolve, false, OsiHintTry);
        // objlim and all slack
        double direction = solver->getObjSenseInCbc();
        solver->setDblParam(OsiDualObjectiveLimit, 1.0e50 * direction);
        CoinWarmStartBasis *basis = dynamic_cast< CoinWarmStartBasis * >(solver->getEmptyWarmStart());
        solver->setWarmStart(basis);
        delete basis;
        bool changed = true;
        hotstartPriorities_ = new int[numberColumns];
        for (int iColumn = 0; iColumn < numberColumns; iColumn++)
          hotstartPriorities_[iColumn] = 1;
        while (changed) {
          changed = false;
          solver->resolve();
          if (!solver->isProvenOptimal()) {
            possible = false;
            break;
          }
          const double *dj = solver->getReducedCost();
          const double *colLower = solver->getColLower();
          const double *colUpper = solver->getColUpper();
          const double *solution = solver->getColSolution();
          int nAtLbNatural = 0;
          int nAtUbNatural = 0;
          int nZeroDj = 0;
          int nForced = 0;
          for (int iColumn = 0; iColumn < numberColumns; iColumn++) {
            double value = solution[iColumn];
            value = std::max(value, saveLower[iColumn]);
            value = std::min(value, saveUpper[iColumn]);
            if (solver->isInteger(iColumn)) {
              assert(fabs(value - solution[iColumn]) <= integerTolerance);
              if (hotstartPriorities_[iColumn] == 1) {
                if (dj[iColumn] < -1.0e-6) {
                  // negative dj
                  if (saveUpper[iColumn] == colUpper[iColumn]) {
                    nAtUbNatural++;
                    hotstartPriorities_[iColumn] = 2;
                    solver->setColLower(iColumn, saveLower[iColumn]);
                    solver->setColUpper(iColumn, saveUpper[iColumn]);
                  } else {
                    nForced++;
                  }
                } else if (dj[iColumn] > 1.0e-6) {
                  // positive dj
                  if (saveLower[iColumn] == colLower[iColumn]) {
                    nAtLbNatural++;
                    hotstartPriorities_[iColumn] = 2;
                    solver->setColLower(iColumn, saveLower[iColumn]);
                    solver->setColUpper(iColumn, saveUpper[iColumn]);
                  } else {
                    nForced++;
                  }
                } else {
                  // zero dj
                  nZeroDj++;
                }
              }
            }
          }
#if CBC_USEFUL_PRINTING > 1
          printf("%d forced, %d naturally at lower, %d at upper - %d zero dj\n",
            nForced, nAtLbNatural, nAtUbNatural, nZeroDj);
#endif
          if (nAtLbNatural || nAtUbNatural) {
            changed = true;
          } else {
            if (nForced + nZeroDj > 5000 || (nForced + nZeroDj) * 2 > numberIntegers_)
              possible = false;
          }
        }
        delete solver;
      } else if (possible) {
        // general integers - not so good
        int *prioritiesIn = new int[numberColumns];
        memset(prioritiesIn, 0, numberColumns * sizeof(int));
        for (int i = 0; i < numberObjects_; i++) {
          OsiObject *object = object_[i];
          prioritiesIn[object->columnNumber()] = object->priority();
        }
      } else {
        moreSpecialOptions_ &= ~1024;
      }
      if (possible) {
        setHotstartSolution(bestSolution_);
        if (!saveCompare) {
          // create depth first comparison
          saveCompare = nodeCompare_;
          // depth first
          nodeCompare_ = new CbcCompareDepth();
          tree_->setComparison(*nodeCompare_);
          hotstartObjectiveValue = getCutoff();
        }
      } else {
        delete[] hotstartPriorities_;
        hotstartPriorities_ = nullptr;
      }
    }
#endif
#if HOTSTART > 0
    if (hotstartSolution_ && !hotstartPriorities_) {
      // Set up hot start
      OsiSolverInterface *solver = solver_->clone();
      double direction = solver_->getObjSenseInCbc();
      int numberColumns = solver->getNumCols();
      double *saveLower = CoinCopyOfArray(solver->getColLower(), numberColumns);
      double *saveUpper = CoinCopyOfArray(solver->getColUpper(), numberColumns);
      // move solution
      solver->setColSolution(hotstartSolution_);
      // point to useful information
      const double *saveSolution = testSolution_;
      testSolution_ = solver->getColSolution();
      OsiBranchingInformation usefulInfo = usefulInformation();
      testSolution_ = saveSolution;
      /*
            Run through the objects and use feasibleRegion() to set variable
         bounds so as to fix the variables specified in the objects at their
         value in this solution. Since the object list contains (at least) one
         object for every integer variable, this has the effect of fixing all
         integer variables.
            */
      for (int i = 0; i < numberObjects_; i++)
        object_[i]->feasibleRegion(solver, &usefulInfo);
      solver->resolve();
      assert(solver->isProvenOptimal());
      double gap = std::max(
        (solver->getObjValue() - solver_->getObjValue()) * direction, 0.0);
      const double *dj = solver->getReducedCost();
      const double *colLower = solver->getColLower();
      const double *colUpper = solver->getColUpper();
      const double *solution = solver->getColSolution();
      int nAtLbNatural = 0;
      int nAtUbNatural = 0;
      int nAtLbNaturalZero = 0;
      int nAtUbNaturalZero = 0;
      int nAtLbFixed = 0;
      int nAtUbFixed = 0;
      int nAtOther = 0;
      int nAtOtherNatural = 0;
      int nNotNeeded = 0;
      delete[] hotstartSolution_;
      hotstartSolution_ = new double[numberColumns];
      delete[] hotstartPriorities_;
      hotstartPriorities_ = new int[numberColumns];
      int *order = (int *)saveUpper;
      int nFix = 0;
      double bestRatio = COIN_DBL_MAX;
      for (int iColumn = 0; iColumn < numberColumns; iColumn++) {
        double value = solution[iColumn];
        value = std::max(value, saveLower[iColumn]);
        value = std::min(value, saveUpper[iColumn]);
        double sortValue = COIN_DBL_MAX;
        if (solver->isInteger(iColumn)) {
          assert(fabs(value - solution[iColumn]) <= 1.0e-5);
          double value2 = floor(value + 0.5);
          if (dj[iColumn] < -1.0e-6) {
            // negative dj
            // assert (value2==colUpper[iColumn]);
            if (saveUpper[iColumn] == colUpper[iColumn]) {
              nAtUbNatural++;
              sortValue = 0.0;
              double value = -dj[iColumn];
              if (value > gap)
                nFix++;
              else if (gap < value * bestRatio)
                bestRatio = gap / value;
              if (saveLower[iColumn] != colLower[iColumn]) {
                nNotNeeded++;
                sortValue = 1.0e20;
              }
            } else if (saveLower[iColumn] == colUpper[iColumn]) {
              nAtLbFixed++;
              sortValue = dj[iColumn];
            } else {
              nAtOther++;
              sortValue = 0.0;
              if (saveLower[iColumn] != colLower[iColumn] && saveUpper[iColumn] != colUpper[iColumn]) {
                nNotNeeded++;
                sortValue = 1.0e20;
              }
            }
          } else if (dj[iColumn] > 1.0e-6) {
            // positive dj
            // assert (value2==colLower[iColumn]);
            if (saveLower[iColumn] == colLower[iColumn]) {
              nAtLbNatural++;
              sortValue = 0.0;
              double value = dj[iColumn];
              if (value > gap)
                nFix++;
              else if (gap < value * bestRatio)
                bestRatio = gap / value;
              if (saveUpper[iColumn] != colUpper[iColumn]) {
                nNotNeeded++;
                sortValue = 1.0e20;
              }
            } else if (saveUpper[iColumn] == colLower[iColumn]) {
              nAtUbFixed++;
              sortValue = -dj[iColumn];
            } else {
              nAtOther++;
              sortValue = 0.0;
              if (saveLower[iColumn] != colLower[iColumn] && saveUpper[iColumn] != colUpper[iColumn]) {
                nNotNeeded++;
                sortValue = 1.0e20;
              }
            }
          } else {
            // zero dj
            if (value2 == saveUpper[iColumn]) {
              nAtUbNaturalZero++;
              sortValue = 0.0;
              if (saveLower[iColumn] != colLower[iColumn]) {
                nNotNeeded++;
                sortValue = 1.0e20;
              }
            } else if (value2 == saveLower[iColumn]) {
              nAtLbNaturalZero++;
              sortValue = 0.0;
            } else {
              nAtOtherNatural++;
              sortValue = 0.0;
              if (saveLower[iColumn] != colLower[iColumn] && saveUpper[iColumn] != colUpper[iColumn]) {
                nNotNeeded++;
                sortValue = 1.0e20;
              }
            }
          }
#if HOTSTART == 3
          sortValue = -fabs(dj[iColumn]);
#endif
        }
        hotstartSolution_[iColumn] = value;
        saveLower[iColumn] = sortValue;
        order[iColumn] = iColumn;
      }
      COIN_DETAIL_PRINT(printf(
        "** can fix %d columns - best ratio for others is %g on gap of %g\n",
        nFix, bestRatio, gap));
      int nNeg = 0;
      CoinSort_2(saveLower, saveLower + numberColumns, order);
      for (int i = 0; i < numberColumns; i++) {
        if (saveLower[i] < 0.0) {
          nNeg++;
#if HOTSTART == 2 || HOTSTART == 3
          // swap sign ?
          saveLower[i] = -saveLower[i];
#endif
        }
      }
      CoinSort_2(saveLower, saveLower + nNeg, order);
      for (int i = 0; i < numberColumns; i++) {
#if HOTSTART == 1
        hotstartPriorities_[order[i]] = 100;
#else
        hotstartPriorities_[order[i]] = -(i + 1);
#endif
      }
      COIN_DETAIL_PRINT(printf(
        "nAtLbNat %d,nAtUbNat %d,nAtLbNatZero %d,nAtUbNatZero %d,nAtLbFixed "
        "%d,nAtUbFixed %d,nAtOther %d,nAtOtherNat %d, useless %d %d\n",
        nAtLbNatural, nAtUbNatural, nAtLbNaturalZero, nAtUbNaturalZero,
        nAtLbFixed, nAtUbFixed, nAtOther, nAtOtherNatural, nNotNeeded, nNeg));
      delete[] saveLower;
      delete[] saveUpper;
      if (!saveCompare) {
        // create depth first comparison
        saveCompare = nodeCompare_;
        // depth first
        nodeCompare_ = new CbcCompareDepth();
        tree_->setComparison(*nodeCompare_);
        hotstartObjectiveValue = getCutoff();
      }
    }
#endif
    newNode = new CbcNode;
    // Set objective value (not so obvious if NLP etc)
    setObjectiveValue(newNode, nullptr);
    anyAction = -1;
    // To make depth available we may need a fake node
    CbcNode fakeNode;
    phase_ = 3;
    // only allow 1000 passes
    int numberPassesLeft = 1000;
    // This is first crude step
    if (numberAnalyzeIterations_ && !parentModel_) {
      delete[] analyzeResults_;
      // int numberColumns = solver_->getNumCols();
      analyzeResults_ = new double[5 * numberIntegers_];
      numberFixedAtRoot_ = newNode->analyze(this, analyzeResults_);
      if (numberFixedAtRoot_ > 0) {
        COIN_DETAIL_PRINT(printf("%d fixed by analysis\n", numberFixedAtRoot_));
        setPointers(solver_);
        numberFixedNow_ = numberFixedAtRoot_;
      } else if (numberFixedAtRoot_ < 0) {
        COIN_DETAIL_PRINT(printf("analysis found to be infeasible\n"));
        anyAction = -2;
        delete newNode;
        newNode = nullptr;
        feasible = false;
      }
    }
    OsiSolverBranch *branches = nullptr;
    if (!numberNodes_)
      rootObjectiveValue = solver_->getObjValue();
    if (feasible)
      anyAction = chooseBranch(newNode, numberPassesLeft, nullptr, cuts, resolved,
        nullptr, nullptr, nullptr, branches);
    if (anyAction == -2 || newNode->objectiveValue() >= cutoff) {
      if (anyAction != -2) {
        // zap parent nodeInfo
#ifdef COIN_DEVELOP
        printf("zapping CbcNodeInfo %x\n", newNode->nodeInfo()->parent());
#endif
        if (newNode->nodeInfo())
          newNode->nodeInfo()->nullParent();
      }
      deleteNode(newNode);
      newNode = nullptr;
      feasible = false;
    }
  }
  if (newNode && probingInfo_) {
    int number01 = probingInfo_->numberIntegers();
    // const fixEntry * entry = probingInfo_->fixEntries();
    const int *toZero = probingInfo_->toZero();
    // const int * toOne = probingInfo_->toOne();
    // const int * integerVariable = probingInfo_->integerVariable();
    if (toZero[number01]) {
      CglTreeProbingInfo info(*probingInfo_);
      if ((moreSpecialOptions2_ & 64) != 0 && !parentModel_) {
        /*
                Marginal idea. Further exploration probably good. Build some
           extra cliques from probing info. Not quite worth the effort?
              */
        CglProbing generator1;
        generator1.setUsingObjective(false);
        generator1.setMaxPass(1);
        generator1.setMaxPassRoot(1);
        generator1.setMaxLook(100);
        generator1.setRowCuts(3);
        generator1.setMaxElements(300);
        generator1.setMaxProbeRoot(solver_->getNumCols());
        CoinThreadRandom randomGenerator;
        // CglTreeProbingInfo info(solver_);
        info.level = 0;
        info.formulation_rows = solver_->getNumRows();
        info.inTree = false;
        if (parentModel_) {
          info.parentSolver = parentModel_->continuousSolver();
          // indicate if doing full search
          info.hasParent = ((specialOptions_ & 67108864) == 0) ? 1 : 2;
        } else {
          info.hasParent = 0;
          info.parentSolver = nullptr;
        }
        info.originalColumns = originalColumns();
        info.randomNumberGenerator = &randomGenerator;
        info.pass = 4;
        generator1.setMode(8);
        OsiCuts cs;
        generator1.generateCutsAndModify(*solver_, cs, &info);
        // very clunky
        OsiSolverInterface *temp = generator1.cliqueModel(solver_, 2);
        CglPreProcess dummy;
        OsiSolverInterface *newSolver = dummy.cliqueIt(*temp, 0.0001);
        delete temp;
        OsiSolverInterface *fake = nullptr;
        if (newSolver) {
          fake = info.analyze(*newSolver, 1, -1);
          delete newSolver;
        } else {
          fake = info.analyze(*solver_, 1);
        }
        if (fake) {
          // fake->writeMps("fake");
          CglFakeClique cliqueGen(fake);
          cliqueGen.setStarCliqueReport(false);
          cliqueGen.setRowCliqueReport(false);
          cliqueGen.setMinViolation(0.1);
          addCutGenerator(&cliqueGen, 1, "Fake cliques", true, false, false,
            -200);
          generator_[numberCutGenerators_ - 1]->setTiming(true);
          for (int i = 0; i < numberCutGenerators_; i++) {
            CglKnapsackCover *cutGen = dynamic_cast< CglKnapsackCover * >(generator_[i]->generator());
            if (cutGen) {
              cutGen->createCliques(*fake, 2, 200, false);
            }
          }
        }
      }
      if (probingInfo_->packDown()) {
#if CBC_USEFUL_PRINTING > 1
        printf("%d implications on %d 0-1\n", toZero[number01], number01);
#endif
        // Create a cut generator that remembers implications discovered at
        // root.
        CglImplication implication(probingInfo_);
        addCutGenerator(&implication, 1, "ImplicationCuts", true, false, false,
          -200);
        generator_[numberCutGenerators_ - 1]->setGlobalCuts(true);
        generator_[numberCutGenerators_ - 1]->setTiming(true);
      } else {
        delete probingInfo_;
        probingInfo_ = nullptr;
      }
    } else {
      delete probingInfo_;

      probingInfo_ = nullptr;
    }
  }
  /*
      At this point, the root subproblem is infeasible or fathomed by bound
      (newNode == NULL), or we're live with an objective value that satisfies
     the current objective cutoff.
    */
  assert(!newNode || newNode->objectiveValue() <= cutoff);
  // Save address of root node as we don't want to delete it
  /*
      The common case is that the lp relaxation is feasible but doesn't satisfy
      integrality (i.e., newNode->branchingObject(), indicating we've been able
     to select a branching variable). Remove any cuts that have gone slack due
     to forcing monotone variables. Then tack on an CbcFullNodeInfo object and
     full basis (via createInfo()) and stash the new cuts in the nodeInfo (via
      addCuts()). If, by some miracle, we have an integral solution at the root
      (newNode->branchingObject() is NULL), takeOffCuts() will ensure that the
     solver holds a valid solution for use by setBestSolution().
    */
  CoinWarmStartBasis *lastws = nullptr;
  if (feasible && newNode->branchingObject()) {
    if (resolved) {
      takeOffCuts(cuts, false, nullptr);
#ifdef CHECK_CUT_COUNTS
      {
        printf("Number of rows after chooseBranch fix (root)"
               "(active only) %d\n",
          numberRowsAtContinuous_ + numberNewCuts_ + numberOldActiveCuts_);
        const CoinWarmStartBasis *debugws = dynamic_cast< const CoinWarmStartBasis * >(solver_->getWarmStart());
        debugws->print();
        delete debugws;
      }
#endif
    }
    // newNode->createInfo(this,NULL,NULL,NULL,NULL,0,0) ;
    // newNode->nodeInfo()->addCuts(cuts,
    //			 newNode->numberBranches(),whichGenerator_) ;
    if (lastws)
      delete lastws;
    lastws = dynamic_cast< CoinWarmStartBasis * >(solver_->getWarmStart());
  }
  /*
      Continuous data to be used later
    */
  continuousObjective_ = solver_->getObjValue() * solver_->getObjSenseInCbc();
  if (lpStoppedOnTimeLimit(solver_, maximumSecondsReached()))
    continuousObjective_ = bestPossibleObjective_;
  continuousInfeasibilities_ = 0;
  if (newNode) {
    continuousObjective_ = newNode->objectiveValue();
    delete[] continuousSolution_;
    continuousSolution_ = nullptr;
    continuousInfeasibilities_ = newNode->numberUnsatisfied();
  }
  /*
      Bound may have changed so reset in objects
    */
  {
    int i;
    for (i = 0; i < numberObjects_; i++)
      object_[i]->resetBounds(solver_);
  }
  /*
      Feasible? Then we should have either a live node prepped for future
      expansion (indicated by variable() >= 0), or (miracle of miracles) an
      integral solution at the root node.

      initializeInfo sets the reference counts in the nodeInfo object.  Since
      this node is still live, push it onto the heap that holds the live set.
    */
  if (newNode) {
    if (newNode->branchingObject()) {
      newNode->initializeInfo();
      tree_->push(newNode);
      // save pointer to root node - so can pick up bounds
      if (!topOfTree_)
        topOfTree_ = dynamic_cast< CbcFullNodeInfo * >(newNode->nodeInfo());
      if (statistics_) {
        if (numberNodes2_ == maximumStatistics_) {
          maximumStatistics_ = 2 * maximumStatistics_;
          CbcStatistics **temp = new CbcStatistics *[maximumStatistics_];
          memset(temp, 0, maximumStatistics_ * sizeof(CbcStatistics *));
          memcpy(temp, statistics_, numberNodes2_ * sizeof(CbcStatistics *));
          delete[] statistics_;
          statistics_ = temp;
        }
        assert(!statistics_[numberNodes2_]);
        statistics_[numberNodes2_] = new CbcStatistics(newNode, this);
      }
      numberNodes2_++;
#ifdef CHECK_NODE
      printf("Node %x on tree\n", newNode);
#endif
    } else {
      // continuous is integer
      double objectiveValue = newNode->objectiveValue();
      setBestSolution(CBC_SOLUTION, objectiveValue, solver_->getColSolution());
      if (eventHandler) {
        // we are stopping anyway so no need to test return code
        eventHandler->event(CbcEventHandler::solution);
      }
      delete newNode;
      newNode = nullptr;
    }
  }
  /*
      It is possible that strong branching fixes one variable and then the code
     goes round again and again.  This can take too long.  So we need to warn
     user - just once.
    */
  numberLongStrong_ = 0;
  CbcNode *createdNode = nullptr;
#ifdef CBC_THREAD
  if ((specialOptions_ & 2048) != 0)
    numberThreads_ = 0;
  if (numberThreads_) {
    nodeCompare_->sayThreaded(); // need to use addresses
    master_ = new CbcBaseModel(*this, (parallelMode() < -1) ? 1 : 0);
    masterThread_ = master_->masterThread();
  }
#endif
#if !defined(_WIN32)
  // Restrict OpenBLAS to 1 thread during B&B tree search (called once here,
  // not on every resolve).  The root LP is already solved at this point so
  // multi-threaded BLAS is no longer beneficial.  Inside the B&B tree each
  // node LP is tiny; allowing OpenBLAS to use many threads causes severe
  // per-call overhead (thread-pool management >> LP solve time) and
  // non-deterministic floating-point that can change cut counts.  Applies to
  // both single-threaded and parallel CBC (the latter also avoids
  // N_cbc × M_blas thread explosion).
  bool autoSetBLASCap = false;
  if (!parentModel_) {
    autoSetBLASCap = true;
    set_openblas_threads(1);
    set_omp_threads(1);
  }
#endif
  if (feasible) {
    OsiClpSolverInterface *clpSolver = dynamic_cast< OsiClpSolverInterface * >(solver_);
    if (clpSolver && !parentModel_) {
      clpSolver->computeLargestAway();
    }
  }
  /*
      At last, the actual branch-and-cut search loop, which will iterate until
      the live set is empty or we hit some limit (integrality gap, time, node
      count, etc.). The overall flow is to rebuild a subproblem, reoptimise
     using solveWithCuts(), choose a branching pattern with chooseBranch(), and
     finally add the node to the live set.

      The first action is to winnow the live set to remove nodes which are worse
      than the current objective cutoff.
    */
#ifdef CHECK_KNOWN_SOLUTION
  if (solver_->getRowCutDebuggerAlways()) {
    OsiRowCutDebugger *debuggerX = const_cast< OsiRowCutDebugger * >(solver_->getRowCutDebuggerAlways());
    const OsiRowCutDebugger *debugger = solver_->getRowCutDebugger();
    if (!debugger) {
      // infeasible!!
      printf("before search\n");
      const double *lower = solver_->getColLower();
      const double *upper = solver_->getColUpper();
      const double *solution = debuggerX->optimalSolution();
      int numberColumns = solver_->getNumCols();
      for (int i = 0; i < numberColumns; i++) {
        if (solver_->isInteger(i)) {
          if (solution[i] < lower[i] - 1.0e-6 || solution[i] > upper[i] + 1.0e-6)
            printf("**** ");
          printf("%d %g <= %g <= %g\n", i, lower[i], solution[i], upper[i]);
        }
      }
      // abort();
    }
  }
#endif
  {
    // may be able to change cutoff now
    double cutoff = getCutoff();
    double increment = getDblParam(CbcModel::CbcCutoffIncrement);
    if (cutoff > bestObjective_ - increment) {
      cutoff = bestObjective_ - increment;
      setCutoff(cutoff);
    }
  }
#ifdef CBC_THREAD
  int goneParallel = 0;
#endif
#define MAX_DEL_NODE 1
  CbcNode *delNode[MAX_DEL_NODE + 1];
  int nDeleteNode = 0;
  bool stoppedOnMemory = false;
  int memoryCheckInterval = 1;
  int memoryCheckCountdown = 1;
  cbc_node_count lastMemoryCheckNode = numberNodes_;
  // For Printing etc when parallel
  cbc_node_count lastEvery1000 = 0;
  cbc_node_count lastPrintEvery = 0;
#define PERTURB_IN_FATHOM
#ifdef PERTURB_IN_FATHOM
  // allow in fathom
  if ((moreSpecialOptions_ & 262144) != 0)
    specialOptions_ |= 131072;
#endif
  while (true) {
    lockThread();
    // See if we want dantzig row choice
    goToDantzig(100, savePivotMethod);
    // #define REPORT_DYNAMIC 2
#if REPORT_DYNAMIC
    if (numberNodes_ && !parentModel_ && (tree_->empty() || (numberNodes_ % 10000) == 0)) {
      // Get average up and down costs
      double averageUp = 0.0;
      double averageDown = 0.0;
      int numberUp = 0;
      int numberDown = 0;
      int minTimesDown = COIN_INT_MAX;
      int maxTimesDown = 0;
      int neverBranchedDown = 0;
      int infeasibleTimesDown = 0;
      int minTimesUp = COIN_INT_MAX;
      int maxTimesUp = 0;
      int infeasibleTimesUp = 0;
      int neverBranchedUp = 0;
      int neverBranched = 0;
      int i;
      int numberInts = 0;
      bool endOfSearch = tree_->empty();
      int numberUp2 = 0;
      int numberDown2 = 0;
      for (i = 0; i < numberObjects_; i++) {
        OsiObject *object = object_[i];
        CbcSimpleIntegerDynamicPseudoCost *dynamicObject = dynamic_cast< CbcSimpleIntegerDynamicPseudoCost * >(object);
        if (dynamicObject) {
          numberInts++;
          if (dynamicObject->numberTimesUp() || dynamicObject->numberTimesDown()) {
            int nUp = 0;
            int nDown = 0;
            double up = 0.0;
            double down = 0.0;
            if (dynamicObject->numberTimesUp()) {
              numberUp++;
              nUp = dynamicObject->numberTimesUp();
              minTimesUp = std::min(minTimesUp, nUp);
              maxTimesUp = std::max(maxTimesUp, nUp);
              up = dynamicObject->upDynamicPseudoCost();
              averageUp += up;
              numberUp2 += nUp;
              infeasibleTimesUp += dynamicObject->numberTimesUpInfeasible();
            } else {
              neverBranchedUp++;
            }
            if (dynamicObject->numberTimesDown()) {
              numberDown++;
              nDown = dynamicObject->numberTimesDown();
              minTimesDown = std::min(minTimesDown, nDown);
              maxTimesDown = std::max(maxTimesDown, nDown);
              down = dynamicObject->downDynamicPseudoCost();
              averageDown += down;
              numberDown2 += dynamicObject->numberTimesDown();
              infeasibleTimesDown += dynamicObject->numberTimesDownInfeasible();
            } else {
              neverBranchedDown++;
            }
#if REPORT_DYNAMIC > 1
#if REPORT_DYNAMIC == 2
            if (endOfSearch && numberIntegers_ < 400) {
#elif REPORT_DYNAMIC == 3
            if (endOfSearch) {
#else
            {
#endif
              dynamicObject->print(0, 0.0);
            }
#endif
          } else {
            neverBranched++;
#if REPORT_DYNAMIC > 2
#if REPORT_DYNAMIC == 3
            if (endOfSearch && numberIntegers_ < 400) {
#elif REPORT_DYNAMIC == 4
            if (endOfSearch) {
#else
            {
#endif
              printf("col %d - never branched on\n",
                dynamicObject->columnNumber());
            }
#endif
          }
        }
      }
      if (numberUp)
        averageUp /= static_cast< double >(numberUp);
      else
        averageUp = 0.0;
      if (numberDown)
        averageDown /= static_cast< double >(numberDown);
      else
        averageDown = 0.0;
      printf("Report for %d variables (%d never branched on) after %d nodes - "
             "total solves down %d up %d\n",
        numberInts, neverBranched, numberNodes_, numberDown2, numberUp2);
      if ((neverBranchedDown || neverBranchedUp) && endOfSearch)
        printf("odd %d never branched down and %d never branched up\n",
          neverBranchedDown, neverBranchedUp);
      printf("down average %g times (%d infeasible) average increase %g "
             "min/max times (%d,%d)\n",
        static_cast< double >(numberDown2) / numberDown, infeasibleTimesDown,
        averageDown, minTimesDown, maxTimesDown);
      printf("up average %g times (%d infeasible) average increase %g min/max "
             "times (%d,%d)\n",
        static_cast< double >(numberUp2) / numberUp, infeasibleTimesUp,
        averageUp, minTimesUp, maxTimesUp);
    }
#endif
    if (tree_->empty()) {
#ifdef CBC_THREAD
      if (parallelMode() > 0 && master_) {
        int anyLeft = master_->waitForThreadsInTree(0);
        if (!anyLeft) {
          master_->stopThreads(-1);
          break;
        }
      } else {
        break;
      }
#else
      break;
#endif
    } else {
      unlockThread();
    }
    // If done 50/100 nodes see if worth trying reduction
    if (numberNodes_ >= nextCheckRestart) {
      if (nextCheckRestart < 100)
        nextCheckRestart = 100;
      else
        nextCheckRestart = COIN_INT_MAX;
      OsiClpSolverInterface *clpSolver = dynamic_cast< OsiClpSolverInterface * >(solver_);
      if (clpSolver && ((specialOptions_ & 131072) == 0) && true) {
        ClpSimplex *simplex = clpSolver->getModelPtr();
        int perturbation = simplex->perturbation();
#if CBC_USEFUL_PRINTING > 1
        printf("Testing its n,s %d %d solves n,s %d %d - pert %d\n",
          numberIterations_, saveNumberIterations, numberSolves_,
          saveNumberSolves, perturbation);
#endif
        if (perturbation == 50 && (numberIterations_ - saveNumberIterations) < 8 * (numberSolves_ - saveNumberSolves)) {
          // switch off perturbation
          simplex->setPerturbation(100);
#if CBC_USEFUL_PRINTING > 1
          printf("Perturbation switched off\n");
#endif
        }
      }
      /*
              Decide if we want to do a restart.
            */
      if (saveSolver && (specialOptions_ & (512 + 32768)) != 0) {
        // getCutoff() can be concurrently updated by a worker thread's
        // setCutoff() call inside doOneNode(), so read it under the lock
        // (found racing by ThreadSanitizer); lockThread()/unlockThread()
        // are no-ops when not running in parallel mode.
        lockThread();
        double currentCutoff = getCutoff();
        unlockThread();
        bool tryNewSearch = solverCharacteristics_->reducedCostsAccurate()
          && (currentCutoff < 1.0e20 && currentCutoff < checkCutoffForRestart);
        int numberColumns = getNumCols();
        if (tryNewSearch) {
          // adding increment back allows current best - tiny bit weaker
          checkCutoffForRestart = currentCutoff + getCutoffIncrement();
#if CBC_USEFUL_PRINTING > 1
          printf("after %d nodes, cutoff %g - looking\n", numberNodes_,
            currentCutoff);
#endif
          saveSolver->resolve();
          double direction = saveSolver->getObjSenseInCbc();
          double gap = checkCutoffForRestart - saveSolver->getObjValue() * direction;
          double tolerance;
          saveSolver->getDblParam(OsiDualTolerance, tolerance);
          if (gap <= 0.0)
            gap = tolerance;
          gap += 100.0 * tolerance;
          double integerTolerance = getDblParam(CbcIntegerTolerance);

          const double *lower = saveSolver->getColLower();
          const double *upper = saveSolver->getColUpper();
          const double *solution = saveSolver->getColSolution();
          const double *reducedCost = saveSolver->getReducedCost();

          int numberFixed = 0;
          int numberFixed2 = 0;
#ifdef COIN_DEVELOP
          printf("gap %g\n", gap);
#endif
          for (int i = 0; i < numberIntegers_; i++) {
            int iColumn = integerVariable_[i];
            double djValue = direction * reducedCost[iColumn];
            if (upper[iColumn] - lower[iColumn] > integerTolerance) {
              if (solution[iColumn] < lower[iColumn] + integerTolerance && djValue > gap) {
                // printf("%d to lb on dj of %g - bounds %g %g\n",
                //     iColumn,djValue,lower[iColumn],upper[iColumn]);
                saveSolver->setColUpper(iColumn, lower[iColumn]);
                numberFixed++;
              } else if (solution[iColumn] > upper[iColumn] - integerTolerance && -djValue > gap) {
                // printf("%d to ub on dj of %g - bounds %g %g\n",
                //     iColumn,djValue,lower[iColumn],upper[iColumn]);
                saveSolver->setColLower(iColumn, upper[iColumn]);
                numberFixed++;
              }
            } else {
              // printf("%d has dj of %g - already fixed to %g\n",
              //     iColumn,djValue,lower[iColumn]);
              numberFixed2++;
            }
          }
#ifdef COIN_DEVELOP
          if ((specialOptions_ & 1) != 0) {
            const OsiRowCutDebugger *debugger = saveSolver->getRowCutDebugger();
            if (debugger) {
              printf("Contains optimal\n");
              OsiSolverInterface *temp = saveSolver->clone();
              const double *solution = debugger->optimalSolution();
              const double *lower = temp->getColLower();
              const double *upper = temp->getColUpper();
              int n = temp->getNumCols();
              for (int i = 0; i < n; i++) {
                if (temp->isInteger(i)) {
                  double value = floor(solution[i] + 0.5);
                  assert(value >= lower[i] && value <= upper[i]);
                  temp->setColLower(i, value);
                  temp->setColUpper(i, value);
                }
              }
              temp->writeMps("reduced_fix");
              delete temp;
              saveSolver->writeMps("reduced");
            } else {
              abort();
            }
          }
          printf("Restart could fix %d integers (%d already fixed)\n",
            numberFixed + numberFixed2, numberFixed2);
#endif
          numberFixed += numberFixed2;
          if (numberFixed * 10 < numberColumns && numberFixed * 4 < numberIntegers_)
            tryNewSearch = false;
        }
        // check for odd cuts
        {
          int iGenerator;
          for (iGenerator = 0; iGenerator < numberCutGenerators_;
            iGenerator++) {
            CglCutGenerator *generator = generator_[iGenerator]->generator();

            if (generator->needsOriginalModel())
              break;
          }
          if (iGenerator < numberCutGenerators_)
            tryNewSearch = false;
        }
#ifdef CONFLICT_CUTS
        // temporary
        // if ((moreSpecialOptions_&4194304)!=0)
        // tryNewSearch=false;
#endif
        if (tryNewSearch) {
          // back to solver without cuts?
          // Yes as otherwise not totally safe
          // OsiSolverInterface *solver2 = saveSolver->clone();
          OsiSolverInterface *solver2 = continuousSolver_->clone();
          const double *lower = saveSolver->getColLower();
          const double *upper = saveSolver->getColUpper();
          for (int i = 0; i < numberIntegers_; i++) {
            int iColumn = integerVariable_[i];
            solver2->setColLower(iColumn, lower[iColumn]);
            solver2->setColUpper(iColumn, upper[iColumn]);
          }
          // swap
          delete saveSolver;
          saveSolver = solver2;
          double *newSolution = new double[numberColumns];
          double objectiveValue = checkCutoffForRestart;
          // Save the best solution so far.
          CbcSerendipity heuristic(*this);
          // bestSolution_/bestObjective_ can be concurrently updated by a
          // worker thread (under lockThread()) inside doOneNode(), so read
          // them here under the same lock; setInputSolution() copies the
          // array immediately, so it's safe to call while holding the lock.
          lockThread();
          if (bestSolution_)
            heuristic.setInputSolution(bestSolution_, bestObjective_);
          unlockThread();
          // Magic number
          heuristic.setFractionSmall(0.8);
          // `pumpTune' to stand-alone solver for explanations.
          heuristic.setFeasibilityPumpOptions(1008013);
          // Use numberNodes to say how many are original rows
          heuristic.setNumberNodes(continuousSolver_->getNumRows());
#ifdef COIN_DEVELOP
          if (continuousSolver_->getNumRows() < solver_->getNumRows())
            printf("%d rows added ZZZZZ\n",
              solver_->getNumRows() - continuousSolver_->getNumRows());
#endif
          double restartBestPossible = -COIN_DBL_MAX;
          int returnCode = heuristic.smallBranchAndBound(
            saveSolver, -1, newSolution, objectiveValue,
            checkCutoffForRestart, "Reduce", &restartBestPossible);
          if (returnCode < 0) {
#ifdef COIN_DEVELOP
            printf("Restart - not small enough to do search after fixing\n");
#endif
            delete[] newSolution;
          } else {
            // 1 for sol'n, 2 for finished, 3 for both
            if ((returnCode & 1) != 0) {
              // increment number of solutions so other heuristics can test
              numberSolutions_++;
              numberHeuristicSolutions_++;
              lastHeuristic_ = nullptr;
              setBestSolution(CBC_ROUNDING, objectiveValue, newSolution);
            }
            delete[] newSolution;
#ifdef CBC_THREAD
            if (master_) {
              lockThread();
              if (parallelMode() > 0) {
                while (master_->waitForThreadsInTree(0)) {
                  lockThread();
                  double dummyBest;
                  tree_->cleanTree(this, -COIN_DBL_MAX, dummyBest);
                  // unlockThread();
                }
              } else {
                double dummyBest;
                tree_->cleanTree(this, -COIN_DBL_MAX, dummyBest);
              }
              master_->waitForThreadsInTree(2);
              delete master_;
              master_ = nullptr;
              masterThread_ = nullptr;
            }
#endif
            if (tree_->size()) {
              double dummyBest;
              tree_->cleanTree(this, -COIN_DBL_MAX, dummyBest);
            }
            useRestartBound(restartBestPossible, (returnCode & 2) != 0);
            break;
          }
        }
        delete saveSolver;
        saveSolver = nullptr;
      }
    }
    /* Check for abort on limits. RSS sampling is more expensive than the
       other checks, and node counts can stall or jump in parallel search. */
#ifdef CBC_THREAD
    if (master_)
      lockThread();
#endif
    bool stopping = stoppingCriterionReachedImpl(false);
    if (!stopping && (--memoryCheckCountdown == 0
                       || numberNodes_ - lastMemoryCheckNode >= memoryCheckInterval)) {
      stopping = stoppedOnMemory = checkMemoryLimit(&memoryCheckInterval);
      memoryCheckCountdown = memoryCheckInterval;
      lastMemoryCheckNode = numberNodes_;
    }
#ifdef CBC_THREAD
    if (master_)
      unlockThread();
#endif
    if (stopping)
      break;
#ifdef BONMIN
    assert(!solverCharacteristics_->solutionAddsCuts() || solverCharacteristics_->mipFeasible());
#endif
    if (!parallelMode()) {
      CbcCompareDefault *compare = dynamic_cast< CbcCompareDefault * >(nodeCompare_);
      if (compare)
        compare->updateDive(this);
    }
    // replace current cutoff?
    // In parallel mode read getCutoff() under the masterMutex to avoid racing
    // with a worker thread that may be writing it via setCutoff().
#ifdef CBC_THREAD
    if (master_)
      lockThread();
#endif
    bool cutoffImproved = (cutoff > getCutoff());
    double latestCutoff = getCutoff();
#ifdef CBC_THREAD
    if (master_)
      unlockThread();
#endif
    if (cutoffImproved) {
      double newCutoff = latestCutoff;
      if (analyzeResults_) {
        // see if we could fix any (more)
        int n = 0;
        double *newLower = analyzeResults_;
        double *objLower = newLower + numberIntegers_;
        double *newUpper = objLower + numberIntegers_;
        double *objUpper = newUpper + numberIntegers_;
        for (int i = 0; i < numberIntegers_; i++) {
          if (objLower[i] > newCutoff) {
            n++;
            if (objUpper[i] > newCutoff) {
              newCutoff = -COIN_DBL_MAX;
              break;
            }
            // add as global cut
            objLower[i] = -COIN_DBL_MAX;
            OsiRowCut rc;
            rc.setLb(newLower[i]);
            rc.setUb(COIN_DBL_MAX);
            double one = 1.0;
            rc.setRow(1, integerVariable_ + i, &one, false);
            rc.setGloballyValidAsInteger(2);
            globalCuts_.addCutIfNotDuplicate(rc);
          } else if (objUpper[i] > newCutoff) {
            n++;
            // add as global cut
            objUpper[i] = -COIN_DBL_MAX;
            OsiRowCut rc;
            rc.setLb(-COIN_DBL_MAX);
            rc.setUb(newUpper[i]);
            double one = 1.0;
            rc.setRow(1, integerVariable_ + i, &one, false);
            rc.setGloballyValidAsInteger(2);
            globalCuts_.addCutIfNotDuplicate(rc);
          }
        }
        if (newCutoff == -COIN_DBL_MAX) {
          COIN_DETAIL_PRINT(printf("Root analysis says finished\n"));
        } else if (n > numberFixedNow_) {
          COIN_DETAIL_PRINT(printf("%d more fixed by analysis - now %d\n",
            n - numberFixedNow_, n));
          numberFixedNow_ = n;
        }
      }
      if (eventHandler) {
        if (!eventHandler->event(CbcEventHandler::solution)) {
          eventHappened_ = true; // exit
        }
      }
      lockThread();
      // getCutoff() can be concurrently updated by a worker thread's
      // setCutoff() call inside doOneNode(), so read it under the lock
      // taken just above (found racing by ThreadSanitizer).
      if (eventHandler) {
        newCutoff = getCutoff();
      }
      /*
              Clean the tree to reflect the new solution, then see if the
              node comparison predicate wants to make any changes. If so,
              call setComparison for the side effect of rebuilding the heap.
            */
      tree_->cleanTree(this, newCutoff, bestPossibleObjective_);
      if (nodeCompare_->newSolution(this) || nodeCompare_->newSolution(this, continuousObjective_, continuousInfeasibilities_)) {
        tree_->setComparison(*nodeCompare_);
      }
      if (tree_->empty()) {
        continue;
      }
      unlockThread();
    }
#ifdef CBC_THREAD
    if (master_) {
      lockThread();
      cutoff = getCutoff();
      unlockThread();
    } else
#endif
      cutoff = getCutoff();
    /*
            Periodic activities: Opportunities to
            + tweak the nodeCompare criteria,
            + check if we've closed the integrality gap enough to quit,
            + print a summary line to let the user know we're working
        */
    if (numberNodes_ >= lastEvery1000) {
      lockThread();
      // See if we want dantzig row choice
      goToDantzig(1000, savePivotMethod);
      if ((specialOptions_ & 2048) == 0 || true) {
        if (numberNodes_ < 100)
          lastEvery1000 = numberNodes_ + 10;
        else if (numberNodes_ < 1000)
          lastEvery1000 = numberNodes_ + 100;
        else if (numberNodes_ < 2000)
          lastEvery1000 = numberNodes_ + 200;
        else if (numberNodes_ < 4000)
          lastEvery1000 = numberNodes_ + 500;
        else
          lastEvery1000 = numberNodes_ + 1000;
      } else {
        lastEvery1000 = numberNodes_ + 1000;
      }
      bool redoTree = nodeCompare_->every1000Nodes(this, numberNodes_);
      // check for ctrl-c
      if (parentModel_ && (specialOptions_ & 2048) == 0) {
        // in restarted search
        CbcModel *model = parentModel_;
        while (model) {
          if (model->eventHappened()) {
            sayEventHappened();
            setProblemStatus(5);
            break;
          }
          model = model->parentModel();
        }
      }
#ifdef CHECK_CUT_SIZE
      verifyCutSize(tree_, *this);
#endif
      // redo tree if requested
      if (redoTree)
        tree_->setComparison(*nodeCompare_);
      unlockThread();
    }
    // Had hotstart before, now switched off
    if (saveCompare && (!hotstartSolution_ || getCutoff() < hotstartObjectiveValue)) {
      delete[] hotstartSolution_;
      delete[] hotstartPriorities_;
      hotstartSolution_ = nullptr;
      hotstartPriorities_ = nullptr;
      // hotstart switched off
      delete nodeCompare_; // off depth first
      nodeCompare_ = saveCompare;
      saveCompare = nullptr;
      // redo tree
      lockThread();
      tree_->setComparison(*nodeCompare_);
      unlockThread();
    }
    sampleParallelDualBound();
    sampleTreeDualBound();
    if ((numberNodes_ >= lastPrintEvery && CoinWallclockTime() - lastSecPrintProgress_ > secsPrintFrequency_)||!numberNodes_) {
      lastPrintEvery = numberNodes_ + printFrequency_;
      lockThread();
      int nNodes = tree_->size();

      // MODIF PIERRE
      bestPossibleObjective_ = tree_->getBestPossibleObjective();
#ifdef CBC_THREAD
      if (parallelMode() > 0 && master_) {
        // need to adjust for ones not on tree
        int numberThreads = master_->numberThreads();
        for (int i = 0; i < numberThreads; i++) {
          CbcThread *child = master_->child(i);
          // Use the atomic objective-value snapshot rather than
          // dereferencing child->node() here: the worker thread may be
          // concurrently processing (and possibly deleting) that very node,
          // and objectiveValue_ itself can be mutated while doOneNode runs,
          // so reading it directly from another thread is a data race.
          double value = child->nodeObjectiveValue();
          if (value < COIN_DBL_MAX) {
            // adjust
            bestPossibleObjective_ = std::min(bestPossibleObjective_, value);
          }
        }
      }
      if (parallelMode() && !numberNodes_ && newNode) {
        // update newNode
        newNode->setObjectiveValue(rootObjectiveValue);
      }
#endif
      // In parallel mode read bestObjective_ under the masterMutex to avoid
      // racing with a worker thread that may be writing it (same pattern as
      // getCutoff() and canStopOnGap() elsewhere in this loop).
      double currentBestObj = trueBestObjValue();
      unlockThread();
#if CBC_USEFUL_PRINTING > 1
      if (getCutoff() < 1.0e20) {
        if (fabs(getCutoff() - (bestObjective_ - getCutoffIncrement())) > 1.0e-6 && !parentModel_)
          printf("model cutoff in status %g, best %g, increment %g\n",
            getCutoff(), bestObjective_, getCutoffIncrement());
        assert(getCutoff() < bestObjective_ - getCutoffIncrement() + 1.0e-6 + 1.0e-10 * fabs(bestObjective_));
      }
#endif
      reportDualBound(bestPossibleObjective_, "bound");
      if (!intParam_[CbcPrinting]) {
        // Parallel may not have any nodes
        if (!nNodes)
          bestPossibleObjective_ = lastBestPossibleObjective;
        else
          lastBestPossibleObjective = bestPossibleObjective_;
        messageHandler()->message(CBC_STATUS, messages())
          << numberNodes_+numberExtraNodes_ << std::max(nNodes, 1) << currentBestObj
          << trueObjValue(bestPossibleObjective_) << getCurrentSeconds() << CoinMessageEol;
      } else if (intParam_[CbcPrinting] == 1) {
        messageHandler()->message(CBC_STATUS2, messages())
          << numberNodes_+numberExtraNodes_ << nNodes << currentBestObj
          << trueObjValue(bestPossibleObjective_) << tree_->lastDepth()
          << tree_->lastUnsatisfied() << tree_->lastObjective()
          << numberIterations_+numberExtraIterations_ << getCurrentSeconds() << CoinMessageEol;
      } else if (!numberExtraIterations_) {
        messageHandler()->message(CBC_STATUS2, messages())
          << numberNodes_+numberExtraNodes_ << nNodes << currentBestObj
          << trueObjValue(bestPossibleObjective_) << tree_->lastDepth()
          << tree_->lastUnsatisfied() << tree_->lastObjective()
          << numberIterations_
          << getCurrentSeconds() << CoinMessageEol;
      } else {
        messageHandler()->message(CBC_STATUS3, messages())
          << numberNodes_ << numberFathoms_ << numberExtraNodes_ << nNodes
          << currentBestObj << trueObjValue(bestPossibleObjective_) << tree_->lastDepth()
          << tree_->lastUnsatisfied() << numberIterations_
          << numberExtraIterations_ << getCurrentSeconds() << CoinMessageEol;
      }
#ifdef CBC_HAS_NAUTY
      if (symmetryInfo_)
        symmetryInfo_->statsOrbits(this, 1);
#endif
#if PRINT_CONFLICT == 1
      if (numberConflictCuts > lastNumberConflictCuts) {
        double length = lengthConflictCuts / numberConflictCuts;
        printf("%d new conflict cuts - total %d - average length %g\n",
          numberConflictCuts - lastNumberConflictCuts, numberConflictCuts,
          length);
        lastNumberConflictCuts = numberConflictCuts;
      }
#endif
      if (eventHandler && !eventHandler->event(CbcEventHandler::treeStatus)) {
        eventHappened_ = true; // exit
      }
      lastSecPrintProgress_ = CoinWallclockTime();
    }
    // See if can stop on gap
    // In parallel mode read bestObjective_ under the masterMutex to avoid
    // racing with a worker thread that may be writing it.
#ifdef CBC_THREAD
    if (master_) {
      lockThread();
      bool gap = canStopOnGap();
      unlockThread();
      if (gap)
        stoppedOnGap_ = true;
    } else
#endif
      if (canStopOnGap()) {
      stoppedOnGap_ = true;
    }

#ifdef CHECK_NODE_FULL
    verifyTreeNodes(tree_, *this);
#endif
#ifdef CHECK_CUT_COUNTS
    verifyCutCounts(tree_, *this);
#endif
    /*
          Now we come to the meat of the loop. To create the active subproblem,
       we'll pop the most promising node in the live set, rebuild the subproblem
       it represents, and then execute the current arm of the branch to create
       the active subproblem.
        */
    CbcNode *node = nullptr;
#ifdef CBC_THREAD
    if (!parallelMode() || parallelMode() == -1) {
#endif
#ifdef CBC_EXPERIMENT_JJF
      int multiplier = (moreSpecialOptions_ >> 3) & 31;
      if (tree_->size() < 16 * multiplier && numberNodes_ > -100 && (specialOptions_ & 2048) == 0) {
        // create breadth first comparison
        // printf("breadth as tree size %d\n",tree_->size());
        CbcCompareObjective breadth;
        tree_->setComparison(breadth);
        node = tree_->bestNode(cutoff);
        tree_->setComparison(*nodeCompare_);
      } else {
        node = tree_->bestNode(cutoff);
      }
#else
    node = tree_->bestNode(cutoff);
#endif
      // Possible one on tree worse than cutoff
      // Weird comparison function can leave ineligible nodes on tree
      if (!node || node->objectiveValue() > cutoff) {
        // Node was already removed from tree by bestNode(); free it to avoid leak.
        if (node) {
          deleteNode(node);
          node = nullptr;
        }
        continue;
      }
      // Do main work of solving node here
      doOneNode(this, node, createdNode);
#ifdef CBC_THREAD
    } else if (parallelMode() > 0) {
      // lockThread();
      // node = tree_->bestNode(cutoff) ;
      // Possible one on tree worse than cutoff
      if (true || !node || node->objectiveValue() > cutoff) {
        assert(master_);
        if (master_) {
          int anyLeft = master_->waitForThreadsInTree(1);
          // may need to go round again
          if (anyLeft) {
            continue;
          } else {
            master_->stopThreads(-1);
          }
        }
      }
      // unlockThread();
    } else {
      // Deterministic parallel
      if ((tree_->size() < std::max(numberThreads_, 8) || hotstartSolution_) && !goneParallel) {
        node = tree_->bestNode(cutoff);
#ifdef SAVE_NODE_INFO
        // Save parent node (for user)
        parentNode_ = node;
#endif
        // Possible one on tree worse than cutoff
        if (!node || node->objectiveValue() > cutoff) {
          if (node) {
            deleteNode(node);
            node = nullptr;
          }
          continue;
        }
        // Do main work of solving node here
        doOneNode(this, node, createdNode);
        assert(createdNode);
        if (!createdNode->active()) {
          delete createdNode;
          createdNode = nullptr;
        } else {
          // Say one more pointing to this
          node->nodeInfo()->increment();
          tree_->push(createdNode);
        }
        if (node->active()) {
          assert(node->nodeInfo());
          if (node->nodeInfo()->numberBranchesLeft()) {
            tree_->push(node);
          } else {
            node->setActive(false);
          }
        } else {
          if (node->nodeInfo()) {
            if (!node->nodeInfo()->numberBranchesLeft())
              node->nodeInfo()->allBranchesGone(); // can clean up
            // So will delete underlying stuff
            node->setActive(true);
          }
          delNode[nDeleteNode++] = node;
          node = nullptr;
        }
        if (nDeleteNode >= MAX_DEL_NODE) {
          for (int i = 0; i < nDeleteNode; i++) {
            // printf("trying to del %d %x\n",i,delNode[i]);
            delete delNode[i];
            // printf("done to del %d %x\n",i,delNode[i]);
          }
          nDeleteNode = 0;
        }
      } else {
        if (fastNodeDepth_ < 1000000) {
          // Split and solve
          master_->deterministicParallel();
        } else {
          // Don't do if many iterations per node
          int totalNodes = numberNodes_ + numberExtraNodes_;
          int totalIterations = numberIterations_ + numberExtraIterations_;
          int nodeThreshold = (stateOfSearch_ < 2) ? 200 : 100; //? 1000 : 250;
          if ((totalNodes * 80 < totalIterations || numberNodes_ < nodeThreshold) && ((goneParallel & 2) == 0)) {
            // Split and solve
            master_->deterministicParallel();
          } else {
            // get best nodes
            CbcNode **best = new CbcNode *[numberThreads_];
            memset(best, 0, numberThreads_ * sizeof(CbcNode *));
            double cutoff = getCutoff();
            int n = 0;
            CbcOneGeneralBranchingObject *genobj[100]; // new later
            CbcNode *putBack[20];
            int nBack = 0;
            for (int i = 0; i < numberThreads_; i++) {
              // get best and pop
              int gotNode = 0;
              while (!gotNode) {
                CbcNode *node = tree_->bestNode(cutoff);
                if (node) {
                  OsiBranchingObject *bobj = node->modifiableBranchingObject();
                  CbcBranchingObject *cbcobj = dynamic_cast< CbcBranchingObject * >(bobj);
                  CbcOneGeneralBranchingObject *oneobj = dynamic_cast< CbcOneGeneralBranchingObject * >(cbcobj);
                  if (oneobj) {
                    bool duplicate = false;
                    for (int j = 0; j < n; j++) {
                      if (genobj[j]) {
                        assert(genobj[j] != oneobj);
                        if (genobj[j]->object_ == oneobj->object_) {
                          // bad
                          duplicate = true;
                          break;
                        }
                      }
                    }
                    if (!duplicate) {
                      genobj[n] = oneobj;
                      best[n++] = node;
                      gotNode = 1;
                    } else {
                      putBack[nBack++] = node;
                      if (nBack > 18) {
                        gotNode = 2;
                        break;
                      }
                    }
                  } else {
                    // take
                    genobj[n] = nullptr;
                    best[n++] = node;
                    gotNode = 1;
                  }
                } else {
                  break;
                }
              }
              if (gotNode == 2)
                break;
            }
            if (nBack) {
              for (int i = 0; i < nBack; i++)
                tree_->push(putBack[i]);
            }
            /* give each to a thread.
               Will return a new general node */
            master_->deterministicParallel(best);
            goneParallel |= 2;
            // now what??
            delete[] best;
          }
        }
        goneParallel |= 1;
      }
    }
#endif
  }
  if (nDeleteNode) {
    for (int i = 0; i < nDeleteNode; i++) {
      delete delNode[i];
    }
    nDeleteNode = 0;
  }
  double pendingThreadBound = COIN_DBL_MAX;
#ifdef CBC_THREAD
  if (master_) {
    master_->stopThreads(-1);
    // Finished workers can still own nodes not yet returned to the tree.
    // Read them before shutdown discards them, after all workers are idle.
    if (parallelMode() > 0) {
      for (int i = 0; i < master_->numberThreads(); i++) {
        CbcThread *child = master_->child(i);
        if (child->returnCode() == 1) {
          pendingThreadBound = std::min(pendingThreadBound, child->nodeObjectiveValue());
          CbcNode *createdNode = child->createdNode();
          if (createdNode)
            pendingThreadBound = std::min(pendingThreadBound, createdNode->objectiveValue());
        }
      }
    }
    master_->waitForThreadsInTree(2);
    // adjust time to allow for children on some systems
    // dblParam_[CbcStartSeconds] -= CoinCpuTimeJustChildren();
  }
#endif
  /*
      End of the non-abort actions. The next block of code is executed if we've
      aborted because we hit one of the limits. Clean up by deleting the live
     set and break out of the node processing loop. Note that on an abort, node
     may have been pushed back onto the tree for further processing, in which
     case it'll be deleted in cleanTree. We need to check.
    */
  // Keep the result of the check that stopped the loop: shutting down
  // workers or cleaning the tree can bring RSS back below the limit.
  stoppedOnMemory = stoppedOnMemory || isMemoryLimitReached();
  if (stoppedOnMemory || stoppingCriterionReachedImpl(false)) {
    double finalBound = pendingThreadBound;
    if (tree_->size())
      finalBound = std::min(finalBound, tree_->getBestPossibleObjective());
    // An empty frontier (or an abandoned subtree) cannot replace the last
    // known bound. Otherwise report the frontier, not the last timed update.
    // Retain a stronger cached bound if node LP roundoff slightly lowers it.
    if (finalBound < COIN_DBL_MAX && !numberStoppedSubTrees_)
      bestPossibleObjective_ = std::min(std::max(finalBound, bestPossibleObjective_), bestObjective_);
    if (tree_->size()) {
      double dummyBest;
      tree_->cleanTree(this, -COIN_DBL_MAX, dummyBest);
    }
    delete nextRowCut_;
    /* order is important here:
     * maximumSecondsReached() should be checked before eventHappened_ and
     * isNodeLimitReached() should be checked after eventHappened_
     * reason is, that at timelimit, eventHappened_ is set to true to make Cbc
     * stop fast and if Ctrl+C is hit, then the nodelimit is set to -1 to make
     * Cbc stop
     */
    if (stoppedOnGap_) {
      messageHandler()->message(CBC_GAP, messages())
        << bestObjective_ - bestPossibleObjective_
        << dblParam_[CbcAllowableGap]
        << dblParam_[CbcAllowableFractionGap] * 100.0 << CoinMessageEol;
      secondaryStatus_ = 2;
      status_ = 0;
    } else if (maximumSecondsReached()) {
      handler_->message(CBC_MAXTIME, messages_) << CoinMessageEol;
      secondaryStatus_ = 4;
      status_ = 1;
    } else if (stoppedOnMemory) {
      handler_->message(CBC_MAXMEMORY, messages_) << CoinMessageEol;
      secondaryStatus_ = 9;
      status_ = 1;
    } else if (numberSolutions_ >= intParam_[CbcMaxNumSol]) {
      handler_->message(CBC_MAXSOLS, messages_) << CoinMessageEol;
      secondaryStatus_ = 6;
      status_ = 1;
    } else if (isNodeLimitReached()) {
      handler_->message(CBC_MAXNODES, messages_) << CoinMessageEol;
      secondaryStatus_ = 3;
      status_ = 1;
    } else if (maximumNumberIterations_ >= 0 && numberIterations_ >= maximumNumberIterations_) {
      handler_->message(CBC_MAXITERS, messages_) << CoinMessageEol;
      secondaryStatus_ = 8;
      status_ = 1;
    } else if (progressStopRequested_) {
      handler_->message(CBC_EVENT, messages_) << CoinMessageEol;
      secondaryStatus_ = 5;
      status_ = 1;
    } else {
      handler_->message(CBC_EVENT, messages_) << CoinMessageEol;
      secondaryStatus_ = 5;
      status_ = 5;
    }
  }
#ifdef CBC_THREAD
  if (master_) {
#ifdef CBC_HAS_NAUTY
    if (rootSymmetryInfo_) {
      // adjust statistics
      for (int iModel = 0; iModel < numberThreads_; iModel++) {
        rootSymmetryInfo_->adjustStats(master_->model(iModel)->rootSymmetryInfo());
      }
    }
#endif
    delete master_;
    master_ = nullptr;
    masterThread_ = nullptr;
  }
#endif
  /*
      That's it, we've exhausted the search tree, or broken out of the loop
     because we hit some limit on evaluation.

      We may have got an intelligent tree so give it one more chance
    */
  // Tell solver we are not in Branch and Cut
  solver_->setHintParam(OsiDoInBranchAndCut, false, OsiHintDo, nullptr);
  tree_->endSearch();
  //  If we did any sub trees - did we give up on any?
  if (numberStoppedSubTrees_)
    status_ = 1;
  if (!parentModel_ && eventHandler) {
    eventHandler->event(CbcEventHandler::endSearch);
    // setup info for printing
    dealWithEventHandler(CbcEventHandler::endSearch, 0.0,
			 nullptr);
  }
  
  if (!status_) {
    // Set best possible unless stopped on gap
    if (secondaryStatus_ != 2)
      bestPossibleObjective_ = bestObjective_;
    handler_->message(CBC_END_GOOD, messages_)
      << trueBestObjValue() << numberIterations_+numberExtraIterations_ << numberNodes_+numberExtraNodes_
      << getCurrentSeconds() << CoinMessageEol;
  } else {
    handler_->message(CBC_END, messages_)
      << trueBestObjValue() << trueObjValue(bestPossibleObjective_) << numberIterations_
      << numberNodes_+numberExtraNodes_ << getCurrentSeconds() << CoinMessageEol;
  }
  if ((progressCsv_ || eventHandler_) && !parentModel_) {
    // final state
    {
      std::unique_lock< std::mutex > lock;
      if (progressMutex_)
        lock = std::unique_lock< std::mutex >(*progressMutex_);
      progressDualSeen_ = std::max(progressDualSeen_, std::min(bestPossibleObjective_, bestObjective_));
      progressLastPrimal_ = std::min(progressLastPrimal_, bestObjective_);
      publishProgress("final", CbcProgressInfo::final, true);
    }
  }
  if ((moreSpecialOptions_ & 4194304) != 0) {
    // Conflict cuts
    int numberCuts = globalCuts_.sizeRowCuts();
    int nConflict = 0;
    double sizeConflict = 0.0;
    for (int i = 0; i < numberCuts; i++) {
      OsiRowCut2 *cut = globalCuts_.cut(i);
      if (cut->whichRow() == 1) {
        nConflict++;
        sizeConflict += cut->row().getNumElements();
      }
    }
    if (nConflict) {
      sizeConflict /= nConflict;
      char general[200];
      sprintf(general, "%d conflict cuts generated - average length %g",
        nConflict, sizeConflict);
      messageHandler()->message(CBC_GENERAL, messages())
        << general << CoinMessageEol;
    }
  }
  if (numberStrongIterations_) 
    handler_->message(CBC_STRONG_STATS, messages_)
      << strongInfo_[0] << numberStrongIterations_ << strongInfo_[2]
      << strongInfo_[1] << CoinMessageEol;
  if (!numberExtraNodes_)
    handler_->message(CBC_OTHER_STATS, messages_)
      << maximumDepthActual_ << numberDJFixed_ << CoinMessageEol;
  else
    handler_->message(CBC_OTHER_STATS2, messages_)
      << maximumDepthActual_ << numberDJFixed_ << numberFathoms_
      << numberExtraNodes_ << numberExtraIterations_ << CoinMessageEol;
  if (parentModel_&&(specialOptions_&2048)==0) {
    // update parent information
    parentModel_->updateStatistics(strongInfo_,numberStrongIterations_,
				   maximumDepthActual_,numberDJFixed_,
				   numberFathoms_,numberExtraNodes_,
				   numberExtraIterations_);
  }
#ifdef CBC_HAS_NAUTY
  if (symmetryInfo_)
    symmetryInfo_->statsOrbits(this, 1);
  if (rootSymmetryInfo_)
    rootSymmetryInfo_->statsOrbits(this, 1);
#endif
  if (doStatistics == 100) {
    for (int i = 0; i < numberObjects_; i++) {
      CbcSimpleIntegerDynamicPseudoCost *obj = dynamic_cast< CbcSimpleIntegerDynamicPseudoCost * >(object_[i]);
      if (obj)
        obj->print();
    }
  }
  if (statistics_) {
    // report in some way
    int *lookup = new int[numberObjects_];
    int i;
    for (i = 0; i < numberObjects_; i++)
      lookup[i] = -1;
    bool goodIds = false; // true;
    for (i = 0; i < numberObjects_; i++) {
      int iColumn = object_[i]->columnNumber();
      if (iColumn >= 0 && iColumn < numberColumns) {
        if (lookup[i] == -1) {
          lookup[i] = iColumn;
        } else {
          goodIds = false;
          break;
        }
      } else {
        goodIds = false;
        break;
      }
    }
    if (!goodIds) {
      delete[] lookup;
      lookup = nullptr;
    }
    if (doStatistics >= 3) {
      printf("  node parent depth column   value                    obj      "
             "inf\n");
      for (i = 0; i < numberNodes2_; i++) {
        statistics_[i]->print(lookup);
      }
    }
    if (doStatistics > 1) {
      // Find last solution
      int k;
      for (k = numberNodes2_ - 1; k >= 0; k--) {
        if (statistics_[k]->endingObjective() != COIN_DBL_MAX && !statistics_[k]->endingInfeasibility())
          break;
      }
      if (k >= 0) {
        int depth = statistics_[k]->depth();
        int *which = new int[depth + 1];
        for (i = depth; i >= 0; i--) {
          which[i] = k;
          k = statistics_[k]->parentNode();
        }
        printf("  node parent depth column   value                    obj      "
               "inf\n");
        for (i = 0; i <= depth; i++) {
          statistics_[which[i]]->print(lookup);
        }
        delete[] which;
      }
    }
    // now summary
    int maxDepth = 0;
    double averageSolutionDepth = 0.0;
    int numberSolutions = 0;
    double averageCutoffDepth = 0.0;
    double averageSolvedDepth = 0.0;
    int numberCutoff = 0;
    int numberDown = 0;
    int numberFirstDown = 0;
    double averageInfDown = 0.0;
    double averageObjDown = 0.0;
    int numberCutoffDown = 0;
    int numberUp = 0;
    int numberFirstUp = 0;
    double averageInfUp = 0.0;
    double averageObjUp = 0.0;
    int numberCutoffUp = 0;
    double averageNumberIterations1 = 0.0;
    double averageValue = 0.0;
    for (i = 0; i < numberNodes2_; i++) {
      int depth = statistics_[i]->depth();
      int way = statistics_[i]->way();
      double value = statistics_[i]->value();
      double startingObjective = statistics_[i]->startingObjective();
      int startingInfeasibility = statistics_[i]->startingInfeasibility();
      double endingObjective = statistics_[i]->endingObjective();
      int endingInfeasibility = statistics_[i]->endingInfeasibility();
      maxDepth = std::max(depth, maxDepth);
      // Only for completed
      averageNumberIterations1 += statistics_[i]->numberIterations();
      averageValue += value;
      if (endingObjective != COIN_DBL_MAX && !endingInfeasibility) {
        numberSolutions++;
        averageSolutionDepth += depth;
      }
      if (endingObjective == COIN_DBL_MAX) {
        numberCutoff++;
        averageCutoffDepth += depth;
        if (way < 0) {
          numberDown++;
          numberCutoffDown++;
          if (way == -1)
            numberFirstDown++;
        } else {
          numberUp++;
          numberCutoffUp++;
          if (way == 1)
            numberFirstUp++;
        }
      } else {
        averageSolvedDepth += depth;
        if (way < 0) {
          numberDown++;
          averageInfDown += startingInfeasibility - endingInfeasibility;
          averageObjDown += endingObjective - startingObjective;
          if (way == -1)
            numberFirstDown++;
        } else {
          numberUp++;
          averageInfUp += startingInfeasibility - endingInfeasibility;
          averageObjUp += endingObjective - startingObjective;
          if (way == 1)
            numberFirstUp++;
        }
      }
    }
    // Now print
    if (numberSolutions)
      averageSolutionDepth /= static_cast< double >(numberSolutions);
    int numberSolved = numberNodes2_ - numberCutoff;
    double averageNumberIterations2 = numberIterations_ - averageNumberIterations1 - numberIterationsAtContinuous;
    if (numberCutoff) {
      averageCutoffDepth /= static_cast< double >(numberCutoff);
      averageNumberIterations2 /= static_cast< double >(numberCutoff);
    }
    if (numberNodes2_)
      averageValue /= static_cast< double >(numberNodes2_);
    if (numberSolved) {
      averageNumberIterations1 /= static_cast< double >(numberSolved);
      averageSolvedDepth /= static_cast< double >(numberSolved);
    }
    printf(
      "%d solution(s) were found (by branching) at an average depth of %g\n",
      numberSolutions, averageSolutionDepth);
    printf("average value of variable being branched on was %g\n",
      averageValue);
    printf("%d nodes were cutoff at an average depth of %g with iteration "
           "count of %g\n",
      numberCutoff, averageCutoffDepth, averageNumberIterations2);
    printf("%d nodes were solved at an average depth of %g with iteration "
           "count of %g\n",
      numberSolved, averageSolvedDepth, averageNumberIterations1);
    if (numberDown) {
      averageInfDown /= static_cast< double >(numberDown);
      averageObjDown /= static_cast< double >(numberDown);
    }
    printf("Down %d nodes (%d first, %d second) - %d cutoff, rest decrease "
           "numinf %g increase obj %g\n",
      numberDown, numberFirstDown, numberDown - numberFirstDown,
      numberCutoffDown, averageInfDown, averageObjDown);
    if (numberUp) {
      averageInfUp /= static_cast< double >(numberUp);
      averageObjUp /= static_cast< double >(numberUp);
    }
    printf("Up %d nodes (%d first, %d second) - %d cutoff, rest decrease "
           "numinf %g increase obj %g\n",
      numberUp, numberFirstUp, numberUp - numberFirstUp, numberCutoffUp,
      averageInfUp, averageObjUp);
    for (i = 0; i < numberNodes2_; i++)
      delete statistics_[i];
    delete[] statistics_;
    statistics_ = nullptr;
    maximumStatistics_ = 0;
    delete[] lookup;
  }
  /*
      If we think we have a solution, restore and confirm it with a call to
      setBestSolution().  We need to reset the cutoff value so as not to fathom
      the solution on bounds.  Note that calling setBestSolution( ..., true)
      leaves the continuousSolver_ bounds vectors fixed at the solution value.

      Running resolve() here is a failsafe --- setBestSolution has already
      reoptimised using the continuousSolver_. If for some reason we fail to
      prove optimality, run the problem again after instructing the solver to
      tell us more.

      If all looks good, replace solver_ with continuousSolver_, so that the
      outside world will be able to obtain information about the solution using
      public methods.

      Don't replace if we are trying to save cuts
    */
  if (bestSolution_ && (solverCharacteristics_->solverType() < 2 || solverCharacteristics_->solverType() == 4) && ((specialOptions_ & 8388608) == 0 || (specialOptions_ & 2048) != 0)) {
    setCutoff(1.0e50); // As best solution should be worse than cutoff
    // change cutoff as constraint if wanted
    if (cutoffRowNumber_ >= 0) {
      if (solver_->getNumRows() > cutoffRowNumber_)
        solver_->setRowUpper(cutoffRowNumber_, 1.0e50);
    }
    // also in continuousSolver_
    if (continuousSolver_) {
      // Solvers know about direction
      double direction = solver_->getObjSenseInCbc();
      continuousSolver_->setDblParam(OsiDualObjectiveLimit, 1.0e50 * direction);
    }
    phase_ = 5;
    double increment = getDblParam(CbcModel::CbcCutoffIncrement);
    if ((specialOptions_ & 4) == 0)
      bestObjective_ += 100.0 * increment + 1.0e-3; // only set if we are going to solve
    // if lazy constraints need solver with constraints
    if (atSolutionSolver_) {
      delete solver_;
      solver_ = atSolutionSolver_;
      solverCharacteristics_ = dynamic_cast< OsiBabSolver * >(solver_->getAuxiliaryInfo());
      delete continuousSolver_;
      continuousSolver_ = solver_->clone();
      atSolutionSolver_ = nullptr;
    }
    // was not a good idea to set max time on solvers anyway
    // Diagnostic timing: this final setBestSolution() call runs *after* the
    // CBC_END_GOOD/CBC_END message just above has already printed the
    // "Stopped"/"Optimal" summary line, but can itself still run for a long
    // time (checkSolution()'s LP resolve(s) on large/degenerate models).
    // Bracket it so a silent tail after the summary line is never invisible.
    {
      double setBestStart = CoinWallclockTime();
      setBestSolution(CBC_END_SOLUTION, bestObjective_, bestSolution_, 1);
      double setBestElapsed = CoinWallclockTime() - setBestStart;
      if (messageHandler()->logLevel() >= 1 && setBestElapsed > 1.0) {
        printf("  Post-summary setBestSolution() (final solution re-check) took %.2fs\n",
          setBestElapsed);
        fflush(stdout);
      }
    }
    currentNode_ = nullptr;
    /* setBestSolution() -> checkSolution() fixes the integer variables to
       their solution values in continuousSolver_ and, when its own internal
       safety-check block runs, reoptimises it to obtain accurate continuous
       values. However continuousSolver_->isProvenOptimal() can be left
       stale-true (reflecting an earlier, different candidate solution that
       was checked previously) even when the bounds have since changed to
       reflect a NEW best solution - e.g. when the "reduced cost fixing"
       restart mechanism (CbcHeuristic::smallBranchAndBound(), invoked with
       fixVariables=0) updates bestObjective_/bestSolution_ without touching
       continuousSolver_'s bounds. Guarding this resolve() on isProvenOptimal()
       (as a previous "optimisation" did) can therefore skip it precisely when
       it is needed, leaving continuousSolver_ - which is both the source of
       the final reported objective/bound AND the seed cloned for any further
       nested restart search - stuck on a stale, worse LP state. Always
       resolve here unconditionally so continuousSolver_ genuinely reflects
       bestSolution_'s fixed bounds. */
    // Diagnostic timing + fix: unlike checkSolution()'s internal resolve
    // (which deliberately resets to an all-slack basis first when allSlack
    // is true), this resolve() used to warm-start from whatever basis
    // continuousSolver_ currently held. On a large/degenerate original model
    // that basis can be far from optimal for the newly-fixed bounds, making
    // this single call take a long time with zero visibility. But if
    // checkSolution() (called by setBestSolution() above) has just fixed
    // (almost) every column's bounds, every value is already known -- there
    // is nothing left to solve for, so grinding through a stale basis only
    // rediscovers values we already have. Reset to an empty (all-slack) warm
    // start first in that case, exactly as checkSolution()'s own allSlack
    // path does, so this converges immediately instead of via many pointless
    // simplex iterations. Print it whenever it's still non-trivial so a
    // silent tail after the "Stopped"/"Optimal" summary line is never
    // mistaken for an external kill with no diagnosable cause.
    {
      double finalResolveStart = CoinWallclockTime();
      // Sanity check: is this actually a warm-started resolve grinding
      // through many iterations from a stale basis (as hypothesized), or is
      // the time going somewhere else entirely (e.g. cold factorization)?
      CoinWarmStartBasis *wsCheck = dynamic_cast< CoinWarmStartBasis * >(continuousSolver_->getWarmStart());
      int numBasicCheck = -1;
      if (wsCheck) {
        numBasicCheck = 0;
        for (int k = 0; k < wsCheck->getNumStructural(); k++)
          if (wsCheck->getStructStatus(k) == CoinWarmStartBasis::basic)
            numBasicCheck++;
        delete wsCheck;
      }
      bool allSlackFP = numberIntegers_ * 4 > continuousSolver_->getNumCols() || continuousSolver_->getNumCols() < 10000;
      if (allSlackFP) {
        CoinWarmStartBasis *slackFP = dynamic_cast< CoinWarmStartBasis * >(continuousSolver_->getEmptyWarmStart());
        continuousSolver_->setWarmStart(slackFP);
        delete slackFP;
      }
      int iterBefore = continuousSolver_->getIterationCount();
      continuousSolver_->resolve();
      int iterAfter = continuousSolver_->getIterationCount();
      double finalResolveElapsed = CoinWallclockTime() - finalResolveStart;
      if (messageHandler()->logLevel() >= 1 && finalResolveElapsed > 1.0) {
        printf("  Post-summary continuousSolver_->resolve() took %.2fs (warmBasic=%d/%d, iters %d->%d, resetToSlack=%s)\n",
          finalResolveElapsed, numBasicCheck, continuousSolver_->getNumCols(), iterBefore, iterAfter,
          allSlackFP ? "yes" : "no");
        fflush(stdout);
      }
    }
    // Deal with funny variables
    if ((moreSpecialOptions2_ & 32768) != 0)
      cleanBounds(continuousSolver_, nullptr);
    if (!continuousSolver_->isProvenOptimal()) {
      continuousSolver_->messageHandler()->setLogLevel(2);
      continuousSolver_->initialSolve();
    }
    delete solver_;
    // above deletes solverCharacteristics_
    solverCharacteristics_ = nullptr;
    solver_ = continuousSolver_;
    setPointers(solver_);
    continuousSolver_ = nullptr;
  }
  /*
      Clean up dangling objects. continuousSolver_ may already be toast.
    */
  delete lastws;
  if (saveObjects) {
    for (int i = 0; i < numberObjects_; i++)
      delete saveObjects[i];
    delete[] saveObjects;
  }
  numberStrong_ = saveNumberStrong;
  numberBeforeTrust_ = saveNumberBeforeTrust;
  delete[] whichGenerator_;
  whichGenerator_ = nullptr;
  delete[] lowerBefore;
  delete[] upperBefore;
  delete[] walkback_;
  walkback_ = nullptr;
  delete[] lastNodeInfo_;
  lastNodeInfo_ = nullptr;
  delete[] lastNumberCuts_;
  lastNumberCuts_ = nullptr;
  delete[] lastCut_;
  lastCut_ = nullptr;
  delete[] addedCuts_;
  addedCuts_ = nullptr;
  // delete persistentInfo;
  // Get rid of characteristics
  solverCharacteristics_ = nullptr;
  if (continuousSolver_) {
    delete continuousSolver_;
    continuousSolver_ = nullptr;
  }
  /*
      Destroy global cuts by replacing with an empty OsiCuts object.
    */
  if ((moreSpecialOptions2_ & 16777216) == 0)
    globalCuts_ = CbcRowCuts();
  delete globalConflictCuts_;
  globalConflictCuts_ = nullptr;
  {
    OsiClpSolverInterface *clpSolver = dynamic_cast< OsiClpSolverInterface * >(solver_);
    if (clpSolver) {
      // Possible restore of pivot method
      if (savePivotMethod) {
        // model may have changed
        savePivotMethod->setModel(nullptr);
        clpSolver->getModelPtr()->setDualRowPivotAlgorithm(*savePivotMethod);
        delete savePivotMethod;
      }
      clpSolver->setLargestAway(-1.0);
    }
  }
  if ((fastNodeDepth_ >= 1000000 || (moreSpecialOptions_ & 33554432) != 0) && (specialOptions_ & 2048) == 0) {
    // delete object off end
    delete object_[numberObjects_];
    object_[numberObjects_] = nullptr; // prevent destructor from re-deleting
    if ((moreSpecialOptions_ & 33554432) == 0)
      fastNodeDepth_ -= 1000000;
    else
      moreSpecialOptions_ &= ~33554432; // clear flag so destructor doesn't re-delete
  }
  delete saveSolver;
  // Undo preprocessing performed during BaB.
  if (strategy_ && strategy_->preProcessState() > 0) {
    // undo preprocessing
    CglPreProcess *process = strategy_->process();
    assert(process);
    int n = originalSolver->getNumCols();
    if (bestSolution_) {
      delete[] bestSolution_;
      bestSolution_ = new double[n];
      process->postProcess(*solver_);
    }
    strategy_->deletePreProcess();
    // Solution now back in originalSolver
    delete solver_;
    solver_ = originalSolver;
    if (bestSolution_) {
      bestObjective_ = solver_->getObjValue() * solver_->getObjSenseInCbc();
      memcpy(bestSolution_, solver_->getColSolution(), n * sizeof(double));
    }
    // put back original objects if there were any
    if (originalObject) {
      int iColumn;
      assert(ownObjects_);
      for (iColumn = 0; iColumn < numberObjects_; iColumn++)
        delete object_[iColumn];
      delete[] object_;
      numberObjects_ = numberOriginalObjects;
      object_ = originalObject;
      delete[] integerVariable_;
      numberIntegers_ = 0;
      for (iColumn = 0; iColumn < n; iColumn++) {
        if (solver_->isInteger(iColumn))
          numberIntegers_++;
      }
      integerVariable_ = new int[numberIntegers_];
      numberIntegers_ = 0;
      for (iColumn = 0; iColumn < n; iColumn++) {
        if (solver_->isInteger(iColumn))
          integerVariable_[numberIntegers_++] = iColumn;
      }
    }
  }
  if (flipObjective)
    flipModel();
  {
    OsiClpSolverInterface *clpSolver = dynamic_cast< OsiClpSolverInterface * >(solver_);
    if (clpSolver)
      clpSolver->setFakeObjective(static_cast< double * >(nullptr));
  }
  moreSpecialOptions_ = saveMoreSpecialOptions;
#ifdef GET_ALL_SOLUTIONS
  if (dblParam_[CbcCutoffIncrement] == -3333.0) {
    // printf("SS %d solutions and %d elements\n",
    //	   nget_All_solutions,get_All_starts[nget_All_solutions]);
    delete[] get_All_rand;
    delete[] get_All_rand2;
  }
#endif
#ifdef CBC_PROBE_10
  if ((specialOptions_ & 2048) == 0 && depth10Probing_) {
    depth10 *info10 = reinterpret_cast< depth10 * >(depth10Probing_);
#ifdef CBC_MORE_PRINTING
    printf("%d 10Depth probes %d success %d bounds changed in %d cuts (%d times infeasible)\n",
      info10->number10Depth, info10->numberGoodProbe10Depth,
      info10->number10ChangedTotal, info10->number10DepthChanged,
      info10->numberInf10Depth);
#endif
    delete info10->probe10Depth;
    delete info10;
    depth10Probing_ = nullptr;
  }
#endif
#if !defined(_WIN32)
  // Keep OpenBLAS capped at 1 thread after B&B too.  Silently reverting to a
  // high thread count here is unsafe: postprocessing (CglPreProcess::postProcess,
  // called right after this function returns) performs further LP resolves,
  // and letting BLAS go multi-threaded there - without any explicit user
  // request - reintroduces the same per-call overhead and non-deterministic
  // floating-point behaviour (differing solve results under CPU contention)
  // that this cap was introduced to avoid during the B&B tree itself. There is
  // currently no user-facing option to opt in to multi-threaded BLAS, so stay
  // at 1 thread unconditionally.
  if (autoSetBLASCap) {
    set_openblas_threads(1);
    set_omp_threads(1);
  }
#endif
  return;
}

// Solve the initial LP relaxation
void CbcModel::initialSolve()
{
  assert(solver_);
  // Double check optimization directions line up
  dblParam_[CbcOptimizationDirection] = solver_->getObjSense();
  // Check if bounds are all integral (as may get messed up later)
  checkModel();
  if (!solverCharacteristics_) {
    OsiBabSolver *solverCharacteristics = dynamic_cast< OsiBabSolver * >(solver_->getAuxiliaryInfo());
    if (solverCharacteristics) {
      solverCharacteristics_ = solverCharacteristics;
    } else {
      // replace in solver
      OsiBabSolver defaultC;
      solver_->setAuxiliaryInfo(&defaultC);
      solverCharacteristics_ = dynamic_cast< OsiBabSolver * >(solver_->getAuxiliaryInfo());
    }
  }
  solverCharacteristics_->setSolver(solver_);
  solver_->setHintParam(OsiDoInBranchAndCut, true, OsiHintDo, nullptr);
#ifdef CBC_HAS_CLP
  OsiClpSolverInterface *clpSolverTL
    = dynamic_cast< OsiClpSolverInterface * >(solver_);
  if (clpSolverTL && dblParam_[CbcMaximumSeconds] < 1.0e8) {
    // Propagate remaining time limit to LP solver, respecting time mode.
    double remaining = std::max(dblParam_[CbcMaximumSeconds] - getCurrentSeconds(), 0.0);
    if (useElapsedTime())
      clpSolverTL->getModelPtr()->setMaximumWallSeconds(remaining);
    else
      clpSolverTL->getModelPtr()->setMaximumSeconds(remaining);
  }
#endif
  solver_->initialSolve();
  solver_->setHintParam(OsiDoInBranchAndCut, false, OsiHintDo, nullptr);
#ifdef CBC_HAS_CLP
  if (clpSolverTL) {
    // Clear LP time limits - they were only for this initialSolve call.
    clpSolverTL->getModelPtr()->setMaximumSeconds(-1.0);
    clpSolverTL->getModelPtr()->setMaximumWallSeconds(-1.0);
  }
#endif
  if (!solver_->isProvenOptimal()) {
    OsiClpSolverInterface *clpSolver
      = dynamic_cast< OsiClpSolverInterface * >(solver_);
    // Do not resolve if presolve found infeasible/unbounded or time limit hit
    if (!clpSolver || (clpSolver->getModelPtr()->secondaryStatus() != 11 && clpSolver->getModelPtr()->status() != 3))
      solver_->resolve();
  }
  // But set up so Jon Lee will be happy
  status_ = -1;
  secondaryStatus_ = -1;
  originalContinuousObjective_ = solver_->getObjValue() * solver_->getObjSense();
  bestPossibleObjective_ = originalContinuousObjective_;
  if (lpStoppedOnTimeLimit(solver_, maximumSecondsReached()))
    bestPossibleObjective_ = -COIN_DBL_MAX; // the LP wasn't solved: no bound
  if (solver_->isProvenDualInfeasible())
    originalContinuousObjective_ = -COIN_DBL_MAX;
  delete[] continuousSolution_;
  continuousSolution_ = nullptr;
  setPointers(solver_);
  solverCharacteristics_ = nullptr;
}

/*! \brief Get an empty basis object

  Return an empty CoinWarmStartBasis object with the requested capacity,
  appropriate for the current solver. The object is cloned from the object
  cached as emptyWarmStart_. If there is no cached object, the routine
  queries the solver for a warm start object, empties it, and caches the
  result.
*/

CoinWarmStartBasis *CbcModel::getEmptyBasis(int ns, int na) const

{
  CoinWarmStartBasis *emptyBasis;
  /*
      Acquire an empty basis object, if we don't yet have one.
    */
  if (emptyWarmStart_ == 0) {
    if (solver_ == 0) {
      throw CoinError("Cannot construct basis without solver!", "getEmptyBasis",
        "CbcModel");
    }
    emptyBasis = dynamic_cast< CoinWarmStartBasis * >(solver_->getEmptyWarmStart());
    if (emptyBasis == 0) {
      throw CoinError(
        "Solver does not appear to use a basis-oriented warm start.",
        "getEmptyBasis", "CbcModel");
    }
    emptyBasis->setSize(0, 0);
    emptyWarmStart_ = dynamic_cast< CoinWarmStart * >(emptyBasis);
  }
  /*
      Clone the empty basis object, resize it as requested, and return.
    */
  emptyBasis = dynamic_cast< CoinWarmStartBasis * >(emptyWarmStart_->clone());
  assert(emptyBasis);
  if (ns != 0 || na != 0)
    emptyBasis->setSize(ns, na);

  return (emptyBasis);
}

/** Default value for the maximum-memory stopping criterion (dblParam_
    [CbcMaxMemory]): the total physical memory installed on the machine,
    in bytes -- i.e. "all the memory", as requested -- if it can be
    determined; otherwise a very large sentinel meaning "not checked",
    following the same convention used for CbcMaximumSeconds/
    CbcMaxSecondsNotImproving above (1.0e100).
*/
static double cbcDefaultMaxMemoryBytes()
{
  size_t totalPhysical = CoinGetTotalPhysicalMemory();
  if (totalPhysical > 0)
    return static_cast< double >(totalPhysical);
  return 1.0e100;
}

/** Default Constructor

  Creates an empty model without an associated solver.
*/
CbcModel::CbcModel()

  : solver_(nullptr)
  , lastCutRoundResolveTime_(-1.0)
  , ownership_(0x80000000)
  , continuousSolver_(nullptr)
  , referenceSolver_(nullptr)
  , atSolutionSolver_(nullptr)
  , defaultHandler_(true)
  , emptyWarmStart_(nullptr)
  , bestObjective_(COIN_DBL_MAX)
  , bestPossibleObjective_(COIN_DBL_MAX)
  , sumChangeObjective1_(0.0)
  , sumChangeObjective2_(0.0)
  , bestSolution_(nullptr)
  , savedSolutions_(nullptr)
  , currentSolution_(nullptr)
  , testSolution_(nullptr)
  , globalConflictCuts_(nullptr)
  , minimumDrop_(1.0e-7)
  , rootCutDropPatience_(1)
  , numberSolutions_(0)
  , incumbentCount_(0)
  , numberSavedSolutions_(0)
  , maximumSavedSolutions_(0)
  , stateOfSearch_(0)
  , whenCuts_(-1)
  , hotstartSolution_(nullptr)
  , hotstartPriorities_(nullptr)
  , numberHeuristicSolutions_(0)
  , numberNodes_(0)
  , lastNodeImprovingFeasSol_(-1)
  , lastTimeImprovingFeasSol_(0)
  , numberNodes2_(0)
  , numberIterations_(0)
  , numberSolves_(0)
  , status_(-1)
  , secondaryStatus_(-1)
  , numberIntegers_(0)
  , numberRowsAtContinuous_(0)
  , cutoffRowNumber_(-1)
  , maximumNumberCuts_(0)
  , phase_(0)
  , currentNumberCuts_(0)
  , maximumDepth_(0)
  , walkback_(nullptr)
  , preProcess_(nullptr)
  , lastNodeInfo_(nullptr)
  , lastCut_(nullptr)
  , lastDepth_(0)
  , lastNumberCuts2_(0)
  , maximumCuts_(0)
  , lastNumberCuts_(nullptr)
  , addedCuts_(nullptr)
  , nextRowCut_(nullptr)
  , currentNode_(nullptr)
  , integerVariable_(nullptr)
  , integerInfo_(nullptr)
  , continuousSolution_(nullptr)
  , usedInSolution_(nullptr)
  , specialOptions_(0)
  , moreSpecialOptions_(0)
  , moreSpecialOptions2_(0)
  , hasNonCbcObjects_(false)
  , topOfTree_(nullptr)
  , subTreeModel_(nullptr)
  , heuristicModel_(nullptr)
  , numberStoppedSubTrees_(0)
  , presolve_(0)
  , numberStrong_(5)
  , numberBeforeTrust_(10)
  , numberPenalties_(20)
  , stopNumberIterations_(-1)
  , penaltyScaleFactor_(3.0)
  , numberAnalyzeIterations_(0)
  , analyzeResults_(nullptr)
  , numberInfeasibleNodes_(0)
  , problemType_(0)
  , printFrequency_(100)
  , secsPrintFrequency_(1)
  , lastSecPrintProgress_(0.0)
  , numberCutGenerators_(0)
  , generator_(nullptr)
  , virginGenerator_(nullptr)
  , numberHeuristics_(0)
  , heuristic_(nullptr)
  , lastHeuristic_(nullptr)
  , fastNodeDepth_(-1)
  , nodeBoundProp_(0)
  , nodeBoundPropMaxDepth_(50)
  , nodeBoundPropMinDepth_(5)
  , nodeBoundPropDepthInterval_(5)
  , diveMaxIterTree_(-1)
  , diveMaxIterRoot_(-1)
  , strongBoostRows_(300)
  , strongBoostSize_(2500)
  , eventHandler_(nullptr)
#ifdef CBC_HAS_NAUTY
  , symmetryInfo_(nullptr)
  , rootSymmetryInfo_(nullptr)
#endif
#ifdef CBC_PROBE_10
  , depth10Probing_(nullptr)
#endif
  , numberObjects_(0)
  , object_(nullptr)
  , ownObjects_(true)
  , originalColumns_(nullptr)
  , howOftenGlobalScan_(3)
  , numberGlobalViolations_(0)
  , numberExtraIterations_(0)
  , numberExtraNodes_(0)
  , numberFathoms_(0)
  , continuousObjective_(COIN_DBL_MAX)
  , originalContinuousObjective_(COIN_DBL_MAX)
  , continuousInfeasibilities_(COIN_INT_MAX)
  , maximumCutPassesAtRoot_(20)
  , maximumCutPasses_(10)
  , stopCutsDepth_(0)
  , preferredWay_(0)
  , currentPassNumber_(0)
  , maximumWhich_(INITIAL_MAXIMUM_WHICH)
  , maximumRows_(0)
  , randomSeed_(-1)
  , multipleRootTries_(0)
  , currentDepth_(0)
  , whichGenerator_(nullptr)
  , maximumStatistics_(0)
  , statistics_(nullptr)
  , maximumDepthActual_(0)
  , numberDJFixed_(0.0)
  , probingInfo_(nullptr)
  , numberFixedAtRoot_(0)
  , numberFixedNow_(0)
  , stoppedOnGap_(false)
  , eventHappened_(false)
  , numberLongStrong_(0)
  , numberOldActiveCuts_(0)
  , numberNewCuts_(0)
  , searchStrategy_(-1)
  , strongStrategy_(0)
  , numberStrongIterations_(0)
  , resolveAfterTakeOffCuts_(true)
  , maximumNumberIterations_(-1)
  , continuousPriority_(COIN_INT_MAX)
  , numberUpdateItems_(0)
  , maximumNumberUpdateItems_(0)
  , updateItems_(nullptr)
  , storedRowCuts_(nullptr)
  , numberThreads_(0)
  , threadMode_(0)
  , numberGlobalCutsIn_(0)
  , roundIntVars_(false)
  , master_(nullptr)
  , masterThread_(nullptr)
  , outputHandler_(nullptr)
{
  memset(intParam_, 0, sizeof(intParam_));
  intParam_[CbcMaxNumNode] = COIN_INT_MAX;
  intParam_[CbcMaxNodesNotImproving] = COIN_INT_MAX;
  intParam_[CbcMaxNumSol] = COIN_INT_MAX / 2;

  memset(dblParam_, 0, sizeof(dblParam_));
  dblParam_[CbcIntegerTolerance] = 1e-6;
  dblParam_[CbcCutoffIncrement] = 1e-4;
  dblParam_[CbcAllowableGap] = 1.0e-6;
  dblParam_[CbcAllowableFractionGap] = 1.0e-4;
  dblParam_[CbcMaximumSeconds] = 1.0e100;
  dblParam_[CbcMaxSecondsNotImproving] = 1.0e100;
  dblParam_[CbcMaxMemory] = cbcDefaultMaxMemoryBytes();
  dblParam_[CbcCurrentCutoff] = 1.0e100;
  dblParam_[CbcOptimizationDirection] = 1.0;
  dblParam_[CbcCurrentObjectiveValue] = 1.0e100;
  dblParam_[CbcCurrentMinimizationObjectiveValue] = 1.0e100;
  strongInfo_[0] = 0;
  strongInfo_[1] = 0;
  strongInfo_[2] = 0;
  strongInfo_[3] = 0;
  strongInfo_[4] = 0;
  strongInfo_[5] = 0;
  strongInfo_[6] = 0;
  keepNamesPreproc = false;
  solverCharacteristics_ = nullptr;
  nodeCompare_ = new CbcCompareDefault();
  problemFeasibility_ = new CbcFeasibilityBase();
  tree_ = new CbcTree();
  branchingMethod_ = nullptr;
  branchingRanker_ = nullptr;
  cutModifier_ = nullptr;
  strategy_ = nullptr;
  parentModel_ = nullptr;
  cbcColLower_ = nullptr;
  cbcColUpper_ = nullptr;
  cbcRowLower_ = nullptr;
  cbcRowUpper_ = nullptr;
  cbcColSolution_ = nullptr;
  cbcRowPrice_ = nullptr;
  cbcReducedCost_ = nullptr;
  cbcRowActivity_ = nullptr;
  appData_ = nullptr;
  handler_ = new CoinMessageHandler();
  handler_->setLogLevel(2);
  messages_ = CbcMessage();
  // eventHandler_ = new CbcEventHandler() ;
}

/** Constructor from solver.

  Creates a model complete with a clone of the solver passed as a parameter.
*/

CbcModel::CbcModel(const OsiSolverInterface &rhs)
  : CbcModel()
{
  // Everything not touched below is already set by the default constructor,
  // which this delegates to; only the solver-derived state is added here.
  solver_ = rhs.clone();
  ownership_ = 0x80000000; // model now owns solver
  if (!solver_->defaultHandler() && solver_->messageHandler() && solver_->messageHandler()->logLevel(0) != -1000)
    passInMessageHandler(solver_->messageHandler());
  handler_->setLogLevel(2);
  referenceSolver_ = solver_->clone();

  // Initialize solution and integer variable vectors
  int numberColumns = solver_->getNumCols();
  if (numberColumns) {
    // Space for current solution
    currentSolution_ = new double[numberColumns];
    usedInSolution_ = new int[numberColumns];
    CoinZeroN(usedInSolution_, numberColumns);
    for (int iColumn = 0; iColumn < numberColumns; iColumn++) {
      if (solver_->isInteger(iColumn))
        numberIntegers_++;
    }
  }
  testSolution_ = currentSolution_;
  if (numberIntegers_) {
    integerVariable_ = new int[numberIntegers_];
    numberIntegers_ = 0;
    for (int iColumn = 0; iColumn < numberColumns; iColumn++) {
      if (solver_->isInteger(iColumn))
        integerVariable_[numberIntegers_++] = iColumn;
    }
  }
}

static int *resizeInt(int *array, int oldLength, int newLength)
{
  if (!array)
    return nullptr;
  assert(newLength > oldLength);
  int *newArray = new int[newLength];
  memcpy(newArray, array, oldLength * sizeof(int));
  delete[] array;
  memset(newArray + oldLength, 0, (newLength - oldLength) * sizeof(int));
  return newArray;
}
static double *resizeDouble(double *array, int oldLength, int newLength)
{
  if (!array)
    return nullptr;
  assert(newLength > oldLength);
  double *newArray = new double[newLength];
  memcpy(newArray, array, oldLength * sizeof(double));
  delete[] array;
  memset(newArray + oldLength, 0, (newLength - oldLength) * sizeof(double));
  return newArray;
}
static void deleteSavedSolutionsArray(double **&savedSolutions,
  int maximumSavedSolutions)
{
  if (!savedSolutions)
    return;
  for (int i = 0; i < maximumSavedSolutions; i++)
    delete[] savedSolutions[i];
  delete[] savedSolutions;
  savedSolutions = nullptr;
}
static double **copySavedSolutionsArray(double *const *savedSolutions,
  int numberSavedSolutions, int maximumSavedSolutions, int numberColumns)
{
  if (!maximumSavedSolutions || !savedSolutions)
    return nullptr;
  double **newSavedSolutions = new double *[maximumSavedSolutions];
  int i = 0;
  for (; i < numberSavedSolutions; i++)
    newSavedSolutions[i] = CoinCopyOfArray(savedSolutions[i], numberColumns + 2);
  for (; i < maximumSavedSolutions; i++)
    newSavedSolutions[i] = nullptr;
  return newSavedSolutions;
}
/*
  Assign a solver to the model (model assumes ownership)

  The integer variable vector is initialized if it's not already present.
  If deleteSolver then current solver deleted (if model owned)

  Assuming ownership matches usage in OsiSolverInterface
  (cf. assignProblem, loadProblem).

  TODO: What to do about solver parameters? A simple copy likely won't do it,
        because the SI must push the settings into the underlying solver. In
        the context of switching solvers in cbc, this means that command line
        settings will get lost. Stash the command line somewhere and reread it
        here, maybe?

  TODO: More generally, how much state should be transferred from the old
        solver to the new solver? Best perhaps to see how usage develops.
        What's done here mimics the CbcModel(OsiSolverInterface) constructor.
*/
void CbcModel::assignSolver(OsiSolverInterface *&solver, bool deleteSolver)

{
  // resize stuff if exists
  if (solver && solver_) {
    int nOld = solver_->getNumCols();
    int nNew = solver->getNumCols();
    if (nNew > nOld) {
      originalColumns_ = resizeInt(originalColumns_, nOld, nNew);
      usedInSolution_ = resizeInt(usedInSolution_, nOld, nNew);
      continuousSolution_ = nullptr;
      hotstartSolution_ = resizeDouble(hotstartSolution_, nOld, nNew);
      bestSolution_ = resizeDouble(bestSolution_, nOld, nNew);
      currentSolution_ = resizeDouble(currentSolution_, nOld, nNew);
      if (savedSolutions_) {
        for (int i = 0; i < maximumSavedSolutions_; i++)
          savedSolutions_[i] = resizeDouble(savedSolutions_[i], nOld + 2, nNew + 2);
      }
    }
  }
  // Keep the current message level for solver (if solver exists)
  if (solver_)
    solver->messageHandler()->setLogLevel(
      solver_->messageHandler()->logLevel());

  if (modelOwnsSolver() && deleteSolver) {
    solverCharacteristics_ = nullptr;
    delete solver_;
  }
  solver_ = solver;
  solver = nullptr;
  setModelOwnsSolver(true);
  /*
      Basis information is solver-specific.
    */
  if (emptyWarmStart_) {
    delete emptyWarmStart_;
    emptyWarmStart_ = 0;
  }
  bestSolutionBasis_ = CoinWarmStartBasis();
  /*
      Initialize integer variable vector.
    */
  numberIntegers_ = 0;
  int numberColumns = solver_->getNumCols();
  int iColumn;
  for (iColumn = 0; iColumn < numberColumns; iColumn++) {
    if (solver_->isInteger(iColumn))
      numberIntegers_++;
  }
  delete[] integerVariable_;
  if (numberIntegers_) {
    integerVariable_ = new int[numberIntegers_];
    numberIntegers_ = 0;
    for (iColumn = 0; iColumn < numberColumns; iColumn++) {
      if (solver_->isInteger(iColumn))
        integerVariable_[numberIntegers_++] = iColumn;
    }
  } else {
    integerVariable_ = nullptr;
  }

  return;
}

// Cloning method

CbcModel *CbcModel::clone(bool cloneHandler)
{
  return new CbcModel(*this, cloneHandler);
}

// Copy constructor.

CbcModel::CbcModel(const CbcModel &rhs, bool cloneHandler)
  : lastCutRoundResolveTime_(rhs.lastCutRoundResolveTime_)
  , continuousSolver_(nullptr)
  , referenceSolver_(nullptr)
  , atSolutionSolver_(nullptr)
  , defaultHandler_(rhs.defaultHandler_)
  , emptyWarmStart_(nullptr)
  , bestObjective_(rhs.bestObjective_)
  , bestPossibleObjective_(rhs.bestPossibleObjective_)
  , sumChangeObjective1_(rhs.sumChangeObjective1_)
  , sumChangeObjective2_(rhs.sumChangeObjective2_)
  , globalConflictCuts_(nullptr)
  , minimumDrop_(rhs.minimumDrop_)
  , rootCutDropPatience_(rhs.rootCutDropPatience_)
  , numberSolutions_(rhs.numberSolutions_)
  , incumbentCount_(rhs.incumbentCount_.load(std::memory_order_relaxed))
  , numberSavedSolutions_(rhs.numberSavedSolutions_)
  , maximumSavedSolutions_(rhs.maximumSavedSolutions_)
  , stateOfSearch_(rhs.stateOfSearch_)
  , whenCuts_(rhs.whenCuts_)
  , numberHeuristicSolutions_(rhs.numberHeuristicSolutions_)
  , numberNodes_(rhs.numberNodes_)
  , lastNodeImprovingFeasSol_(rhs.lastNodeImprovingFeasSol_)
  , lastTimeImprovingFeasSol_(rhs.lastTimeImprovingFeasSol_)
  , numberNodes2_(rhs.numberNodes2_)
  , numberIterations_(rhs.numberIterations_)
  , numberSolves_(rhs.numberSolves_)
  , status_(rhs.status_)
  , secondaryStatus_(rhs.secondaryStatus_)
  , preProcess_(rhs.preProcess_)
  , specialOptions_(rhs.specialOptions_)
  , moreSpecialOptions_(rhs.moreSpecialOptions_)
  , moreSpecialOptions2_(rhs.moreSpecialOptions2_)
  , hasNonCbcObjects_(rhs.hasNonCbcObjects_)
  , topOfTree_(nullptr)
  , subTreeModel_(rhs.subTreeModel_)
  , heuristicModel_(nullptr)
  , numberStoppedSubTrees_(rhs.numberStoppedSubTrees_)
  , presolve_(rhs.presolve_)
  , numberStrong_(rhs.numberStrong_)
  , numberBeforeTrust_(rhs.numberBeforeTrust_)
  , numberPenalties_(rhs.numberPenalties_)
  , stopNumberIterations_(rhs.stopNumberIterations_)
  , penaltyScaleFactor_(rhs.penaltyScaleFactor_)
  , numberAnalyzeIterations_(rhs.numberAnalyzeIterations_)
  , analyzeResults_(nullptr)
  , numberInfeasibleNodes_(rhs.numberInfeasibleNodes_)
  , problemType_(rhs.problemType_)
  , printFrequency_(rhs.printFrequency_)
  , secsPrintFrequency_(rhs.secsPrintFrequency_)
  , lastSecPrintProgress_(rhs.lastSecPrintProgress_)
  , fastNodeDepth_(rhs.fastNodeDepth_)
  , nodeBoundProp_(rhs.nodeBoundProp_)
  , nodeBoundPropMaxDepth_(rhs.nodeBoundPropMaxDepth_)
  , nodeBoundPropMinDepth_(rhs.nodeBoundPropMinDepth_)
  , nodeBoundPropDepthInterval_(rhs.nodeBoundPropDepthInterval_)
  , diveMaxIterTree_(rhs.diveMaxIterTree_)
  , diveMaxIterRoot_(rhs.diveMaxIterRoot_)
  , strongBoostRows_(rhs.strongBoostRows_)
  , strongBoostSize_(rhs.strongBoostSize_)
  , cutPoolFilterSettings_(rhs.cutPoolFilterSettings_)
  , cutAdaptiveSkipSettings_(rhs.cutAdaptiveSkipSettings_)
  , howOftenGlobalScan_(rhs.howOftenGlobalScan_)
  , numberGlobalViolations_(rhs.numberGlobalViolations_)
  , numberExtraIterations_(rhs.numberExtraIterations_)
  , numberExtraNodes_(rhs.numberExtraNodes_)
  , numberFathoms_(rhs.numberFathoms_)
  , continuousObjective_(rhs.continuousObjective_)
  , originalContinuousObjective_(rhs.originalContinuousObjective_)
  , continuousInfeasibilities_(rhs.continuousInfeasibilities_)
  , maximumCutPassesAtRoot_(rhs.maximumCutPassesAtRoot_)
  , maximumCutPasses_(rhs.maximumCutPasses_)
  , stopCutsDepth_(rhs.stopCutsDepth_)
  , preferredWay_(rhs.preferredWay_)
  , currentPassNumber_(rhs.currentPassNumber_)
  , maximumWhich_(rhs.maximumWhich_)
  , maximumRows_(0)
  , randomSeed_(rhs.randomSeed_)
  , solverRandomSeed_(rhs.solverRandomSeed_)
  , multipleRootTries_(rhs.multipleRootTries_)
  , currentDepth_(0)
  , whichGenerator_(nullptr)
  , maximumStatistics_(0)
  , statistics_(nullptr)
  , maximumDepthActual_(0)
  , numberDJFixed_(0.0)
  , probingInfo_(nullptr)
  , numberFixedAtRoot_(rhs.numberFixedAtRoot_)
  , numberFixedNow_(rhs.numberFixedNow_)
  , stoppedOnGap_(rhs.stoppedOnGap_)
  , eventHappened_(rhs.eventHappened_)
  , numberLongStrong_(rhs.numberLongStrong_)
  , numberOldActiveCuts_(rhs.numberOldActiveCuts_)
  , numberNewCuts_(rhs.numberNewCuts_)
  , searchStrategy_(rhs.searchStrategy_)
  , strongStrategy_(rhs.strongStrategy_)
  , numberStrongIterations_(rhs.numberStrongIterations_)
  , resolveAfterTakeOffCuts_(rhs.resolveAfterTakeOffCuts_)
  , maximumNumberIterations_(rhs.maximumNumberIterations_)
  , continuousPriority_(rhs.continuousPriority_)
  , numberUpdateItems_(rhs.numberUpdateItems_)
  , maximumNumberUpdateItems_(rhs.maximumNumberUpdateItems_)
  , updateItems_(nullptr)
  , storedRowCuts_(nullptr)
  , numberThreads_(rhs.numberThreads_)
  , threadMode_(rhs.threadMode_)
  , numberGlobalCutsIn_(rhs.numberGlobalCutsIn_)
  , roundIntVars_(rhs.roundIntVars_)
  , master_(nullptr)
  , masterThread_(nullptr)
  , outputHandler_(rhs.outputHandler_)
{
  memcpy(intParam_, rhs.intParam_, sizeof(intParam_));
  memcpy(dblParam_, rhs.dblParam_, sizeof(dblParam_));
  strongInfo_[0] = rhs.strongInfo_[0];
  strongInfo_[1] = rhs.strongInfo_[1];
  strongInfo_[2] = rhs.strongInfo_[2];
  strongInfo_[3] = rhs.strongInfo_[3];
  strongInfo_[4] = rhs.strongInfo_[4];
  strongInfo_[5] = rhs.strongInfo_[5];
  strongInfo_[6] = rhs.strongInfo_[6];
  keepNamesPreproc = rhs.keepNamesPreproc;
  mipStart_ = rhs.mipStart_;
  progressClockOrigin_ = rhs.progressClockOrigin_;
  progressClockOriginSet_ = rhs.progressClockOriginSet_;
  standaloneProgress_ = rhs.standaloneProgress_;
  standalonePreparation_ = rhs.standalonePreparation_;
  standaloneProgressConsumed_ = rhs.standaloneProgressConsumed_;
  standaloneProgressElapsed_ = rhs.standaloneProgressElapsed_;
  standaloneProgressModel_ = rhs.standaloneProgressModel_;
  if (standaloneProgress_)
    progressLastPrimal_ = rhs.progressLastPrimal_;
  preSearchProgress_ = rhs.preSearchProgress_;
  solverCharacteristics_ = nullptr;
  if (rhs.emptyWarmStart_)
    emptyWarmStart_ = rhs.emptyWarmStart_->clone();
  if (defaultHandler_ || cloneHandler) {
    handler_ = new CoinMessageHandler();
    handler_->setLogLevel(2);
  } else {
    handler_ = rhs.handler_;
  }
  messageHandler()->setLogLevel(rhs.messageHandler()->logLevel());
  numberCutGenerators_ = rhs.numberCutGenerators_;
  if (numberCutGenerators_) {
    generator_ = new CbcCutGenerator *[numberCutGenerators_];
    virginGenerator_ = new CbcCutGenerator *[numberCutGenerators_];
    int i;
    for (i = 0; i < numberCutGenerators_; i++) {
      generator_[i] = new CbcCutGenerator(*rhs.generator_[i]);
      virginGenerator_[i] = new CbcCutGenerator(*rhs.virginGenerator_[i]);
    }
  } else {
    generator_ = nullptr;
    virginGenerator_ = nullptr;
  }
  globalCuts_ = rhs.globalCuts_;
  numberHeuristics_ = rhs.numberHeuristics_;
  if (numberHeuristics_) {
    heuristic_ = new CbcHeuristic *[numberHeuristics_];
    int i;
    for (i = 0; i < numberHeuristics_; i++) {
      heuristic_[i] = rhs.heuristic_[i]->clone();
    }
  } else {
    heuristic_ = nullptr;
  }
  lastHeuristic_ = nullptr;
  if (rhs.eventHandler_) {
    eventHandler_ = rhs.eventHandler_->clone();
  } else {
    eventHandler_ = nullptr;
  }
  ownObjects_ = rhs.ownObjects_;
  if (ownObjects_) {
    numberObjects_ = rhs.numberObjects_;
    if (numberObjects_) {
      // allow for fathomMany
      int n = (fastNodeDepth_ < 1000000 || !cloneHandler) ? numberObjects_ : numberObjects_ + 1;
      object_ = new OsiObject *[n];
      int i;
      for (i = 0; i < n; i++) {
        object_[i] = (rhs.object_[i])->clone();
        CbcObject *obj = dynamic_cast< CbcObject * >(object_[i]);
        // Could be OsiObjects
        if (obj)
          obj->setModel(this);
      }
      // If we didn't allocate the extra fathomMany slot (because !cloneHandler),
      // clear the flags that would cause the destructor to access out-of-bounds memory.
      if (!cloneHandler) {
        if (fastNodeDepth_ >= 1000000 && fastNodeDepth_ < 1001000)
          fastNodeDepth_ -= 1000000;
        if ((moreSpecialOptions_ & 33554432) != 0)
          moreSpecialOptions_ &= ~33554432;
      }
    } else {
      object_ = nullptr;
    }
  } else {
    // assume will be redone
    numberObjects_ = 0;
    object_ = nullptr;
  }
  if (rhs.continuousSolver_) {
    continuousSolver_ = rhs.continuousSolver_->clone();
  } else {
    continuousSolver_ = nullptr;
  }
  if (rhs.referenceSolver_)
    referenceSolver_ = rhs.referenceSolver_->clone();
  else
    referenceSolver_ = nullptr;
  if (rhs.atSolutionSolver_)
    atSolutionSolver_ = rhs.atSolutionSolver_->clone();
  else
    atSolutionSolver_ = nullptr;
  solver_ = rhs.solver_->clone();
  if (rhs.originalColumns_) {
    int numberColumns = solver_->getNumCols();
    originalColumns_ = new int[numberColumns];
    memcpy(originalColumns_, rhs.originalColumns_, numberColumns * sizeof(int));
  } else {
    originalColumns_ = nullptr;
  }
  if (maximumNumberUpdateItems_) {
    updateItems_ = new CbcObjectUpdateData[maximumNumberUpdateItems_];
    for (int i = 0; i < maximumNumberUpdateItems_; i++)
      updateItems_[i] = rhs.updateItems_[i];
  }
  if (maximumWhich_ && rhs.whichGenerator_)
    whichGenerator_ = CoinCopyOfArray(rhs.whichGenerator_, maximumWhich_);
  nodeCompare_ = rhs.nodeCompare_->clone();
  problemFeasibility_ = rhs.problemFeasibility_->clone();
  tree_ = rhs.tree_->clone();
  if (rhs.branchingMethod_)
    branchingMethod_ = rhs.branchingMethod_->clone();
  else
    branchingMethod_ = nullptr;
  branchingRanker_ = rhs.branchingRanker_
    ? new CbcBranchingRanker(*rhs.branchingRanker_) : nullptr;
  if (rhs.cutModifier_)
    cutModifier_ = rhs.cutModifier_->clone();
  else
    cutModifier_ = nullptr;
  cbcColLower_ = nullptr;
  cbcColUpper_ = nullptr;
  cbcRowLower_ = nullptr;
  cbcRowUpper_ = nullptr;
  cbcColSolution_ = nullptr;
  cbcRowPrice_ = nullptr;
  cbcReducedCost_ = nullptr;
  cbcRowActivity_ = nullptr;
  if (rhs.strategy_)
    strategy_ = rhs.strategy_->clone();
  else
    strategy_ = nullptr;
  parentModel_ = rhs.parentModel_;
  appData_ = rhs.appData_;
  messages_ = rhs.messages_;
  ownership_ = rhs.ownership_ | 0x80000000;
  messageHandler()->setLogLevel(rhs.messageHandler()->logLevel());
  numberIntegers_ = rhs.numberIntegers_;
  randomNumberGenerator_ = rhs.randomNumberGenerator_;
  if (numberIntegers_) {
    integerVariable_ = new int[numberIntegers_];
    memcpy(integerVariable_, rhs.integerVariable_,
      numberIntegers_ * sizeof(int));
    integerInfo_ = CoinCopyOfArray(rhs.integerInfo_, solver_->getNumCols());
  } else {
    integerVariable_ = nullptr;
    integerInfo_ = nullptr;
  }
  if (rhs.hotstartSolution_) {
    int numberColumns = solver_->getNumCols();
    hotstartSolution_ = CoinCopyOfArray(rhs.hotstartSolution_, numberColumns);
    hotstartPriorities_ = CoinCopyOfArray(rhs.hotstartPriorities_, numberColumns);
  } else {
    hotstartSolution_ = nullptr;
    hotstartPriorities_ = nullptr;
  }
  if (rhs.bestSolution_) {
    int numberColumns = solver_->getNumCols();
    bestSolution_ = new double[numberColumns];
    memcpy(bestSolution_, rhs.bestSolution_, numberColumns * sizeof(double));
  } else {
    bestSolution_ = nullptr;
  }
  int numberColumns = solver_->getNumCols();
  savedSolutions_ = copySavedSolutionsArray(rhs.savedSolutions_,
    rhs.numberSavedSolutions_, maximumSavedSolutions_, numberColumns);
  // Space for current solution
  if (numberColumns) {
    currentSolution_ = new double[numberColumns];
    continuousSolution_ = nullptr;
    usedInSolution_ = new int[numberColumns];
    CoinZeroN(usedInSolution_, numberColumns);
  } else {
    currentSolution_ = nullptr;
    continuousSolution_ = nullptr;
    usedInSolution_ = nullptr;
  }
  testSolution_ = currentSolution_;
  numberRowsAtContinuous_ = rhs.numberRowsAtContinuous_;
  cutoffRowNumber_ = rhs.cutoffRowNumber_;
  maximumNumberCuts_ = rhs.maximumNumberCuts_;
  phase_ = rhs.phase_;
  currentNumberCuts_ = rhs.currentNumberCuts_;
  maximumDepth_ = rhs.maximumDepth_;
  // These are only used as temporary arrays so need not be filled
  if (maximumNumberCuts_) {
    addedCuts_ = new CbcCountRowCut *[maximumNumberCuts_];
  } else {
    addedCuts_ = nullptr;
  }
  bestSolutionBasis_ = rhs.bestSolutionBasis_;
  nextRowCut_ = nullptr;
  currentNode_ = nullptr;
  if (maximumDepth_) {
    walkback_ = new CbcNodeInfo *[maximumDepth_];
    lastNodeInfo_ = new CbcNodeInfo *[maximumDepth_];
    memset(lastNodeInfo_, 0, maximumDepth_ * sizeof(CbcNodeInfo *));
    lastNumberCuts_ = new int[maximumDepth_];
    memset(lastNumberCuts_, 0, maximumDepth_ * sizeof(int));
  } else {
    walkback_ = nullptr;
    lastNodeInfo_ = nullptr;
    lastNumberCuts_ = nullptr;
  }
  maximumCuts_ = rhs.maximumCuts_;
  if (maximumCuts_) {
    lastCut_ = new const OsiRowCut *[maximumCuts_];
  } else {
    lastCut_ = nullptr;
  }
#ifdef CBC_HAS_NAUTY
  if (rhs.symmetryInfo_)
    symmetryInfo_ = new CbcSymmetry(*rhs.symmetryInfo_);
  else
    symmetryInfo_ = nullptr;
  if (rhs.rootSymmetryInfo_)
    rootSymmetryInfo_ = new CbcSymmetry(*rhs.rootSymmetryInfo_);
  else
    rootSymmetryInfo_ = nullptr;
#endif
#ifdef CBC_PROBE_10
  depth10Probing_ = nullptr;
#endif
  synchronizeModel();
  if (cloneHandler && !defaultHandler_) {
    delete handler_;
    /* We have to clone handlers - otherwise will all be
           writing to same buffer.  So if threads user will
           have to sychronize */
    CoinMessageHandler *handler = rhs.handler_->clone();
    passInMessageHandler(handler);
    defaultHandler_ = true;
  }
}

// Assignment operator
CbcModel &CbcModel::operator=(const CbcModel &rhs)
{
  if (this != &rhs) {
    if (modelOwnsSolver()) {
      solverCharacteristics_ = nullptr;
      delete solver_;
      solver_ = nullptr;
    }
    gutsOfDestructor();
    if (defaultHandler_) {
      delete handler_;
      handler_ = nullptr;
    }
    defaultHandler_ = rhs.defaultHandler_;
    if (defaultHandler_) {
      handler_ = new CoinMessageHandler();
      handler_->setLogLevel(2);
    } else {
      handler_ = rhs.handler_;
    }
    messages_ = rhs.messages_;
    messageHandler()->setLogLevel(rhs.messageHandler()->logLevel());
    if (rhs.solver_) {
      solver_ = rhs.solver_->clone();
    } else {
      solver_ = 0;
    }
    ownership_ = 0x80000000;
    delete continuousSolver_;
    if (rhs.continuousSolver_) {
      continuousSolver_ = rhs.continuousSolver_->clone();
    } else {
      continuousSolver_ = 0;
    }
    delete referenceSolver_;
    if (rhs.referenceSolver_) {
      referenceSolver_ = rhs.referenceSolver_->clone();
    } else {
      referenceSolver_ = nullptr;
    }

    delete atSolutionSolver_;
    if (rhs.atSolutionSolver_) {
      atSolutionSolver_ = rhs.atSolutionSolver_->clone();
    } else {
      atSolutionSolver_ = nullptr;
    }

    delete emptyWarmStart_;
    if (rhs.emptyWarmStart_) {
      emptyWarmStart_ = rhs.emptyWarmStart_->clone();
    } else {
      emptyWarmStart_ = 0;
    }

    bestObjective_ = rhs.bestObjective_;
    bestPossibleObjective_ = rhs.bestPossibleObjective_;
    sumChangeObjective1_ = rhs.sumChangeObjective1_;
    sumChangeObjective2_ = rhs.sumChangeObjective2_;
    delete[] bestSolution_;
    if (rhs.bestSolution_) {
      int numberColumns = rhs.getNumCols();
      bestSolution_ = new double[numberColumns];
      memcpy(bestSolution_, rhs.bestSolution_, numberColumns * sizeof(double));
    } else {
      bestSolution_ = nullptr;
    }
    deleteSavedSolutionsArray(savedSolutions_, maximumSavedSolutions_);
    numberSavedSolutions_ = rhs.numberSavedSolutions_;
    maximumSavedSolutions_ = rhs.maximumSavedSolutions_;
    int numberColumns = rhs.getNumCols();
    if (numberColumns) {
      // Space for current solution
      currentSolution_ = new double[numberColumns];
      continuousSolution_ = nullptr;
      usedInSolution_ = new int[numberColumns];
      CoinZeroN(usedInSolution_, numberColumns);
    } else {
      currentSolution_ = nullptr;
      continuousSolution_ = nullptr;
      usedInSolution_ = nullptr;
    }
    savedSolutions_ = copySavedSolutionsArray(rhs.savedSolutions_,
      rhs.numberSavedSolutions_, maximumSavedSolutions_, numberColumns);
    testSolution_ = currentSolution_;
    minimumDrop_ = rhs.minimumDrop_;
    rootCutDropPatience_ = rhs.rootCutDropPatience_;
    numberSolutions_ = rhs.numberSolutions_;
    incumbentCount_.store(rhs.incumbentCount_.load(std::memory_order_relaxed),
      std::memory_order_relaxed);
    stateOfSearch_ = rhs.stateOfSearch_;
    whenCuts_ = rhs.whenCuts_;
    numberHeuristicSolutions_ = rhs.numberHeuristicSolutions_;
    numberNodes_ = rhs.numberNodes_;
    lastNodeImprovingFeasSol_ = rhs.lastNodeImprovingFeasSol_;
    lastTimeImprovingFeasSol_ = rhs.lastTimeImprovingFeasSol_;
    numberNodes2_ = rhs.numberNodes2_;
    numberIterations_ = rhs.numberIterations_;
    numberSolves_ = rhs.numberSolves_;
    status_ = rhs.status_;
    secondaryStatus_ = rhs.secondaryStatus_;
    specialOptions_ = rhs.specialOptions_;
    moreSpecialOptions_ = rhs.moreSpecialOptions_;
    moreSpecialOptions2_ = rhs.moreSpecialOptions2_;
    hasNonCbcObjects_ = rhs.hasNonCbcObjects_;
    subTreeModel_ = rhs.subTreeModel_;
    heuristicModel_ = nullptr;
    numberStoppedSubTrees_ = rhs.numberStoppedSubTrees_;
    presolve_ = rhs.presolve_;
    numberStrong_ = rhs.numberStrong_;
    numberBeforeTrust_ = rhs.numberBeforeTrust_;
    numberPenalties_ = rhs.numberPenalties_;
    stopNumberIterations_ = rhs.stopNumberIterations_;
    penaltyScaleFactor_ = rhs.penaltyScaleFactor_;
    numberAnalyzeIterations_ = rhs.numberAnalyzeIterations_;
    delete[] analyzeResults_;
    analyzeResults_ = nullptr;
    numberInfeasibleNodes_ = rhs.numberInfeasibleNodes_;
    problemType_ = rhs.problemType_;
    printFrequency_ = rhs.printFrequency_;
    howOftenGlobalScan_ = rhs.howOftenGlobalScan_;
    numberGlobalViolations_ = rhs.numberGlobalViolations_;
    numberExtraIterations_ = rhs.numberExtraIterations_;
    numberExtraNodes_ = rhs.numberExtraNodes_;
    preProcess_ = rhs.preProcess_;
    numberFathoms_ = rhs.numberFathoms_;
    continuousObjective_ = rhs.continuousObjective_;
    originalContinuousObjective_ = rhs.originalContinuousObjective_;
    continuousInfeasibilities_ = rhs.continuousInfeasibilities_;
    maximumCutPassesAtRoot_ = rhs.maximumCutPassesAtRoot_;
    maximumCutPasses_ = rhs.maximumCutPasses_;
    stopCutsDepth_ = rhs.stopCutsDepth_;
    randomSeed_ = rhs.randomSeed_;
    solverRandomSeed_ = rhs.solverRandomSeed_;
    multipleRootTries_ = rhs.multipleRootTries_;
    preferredWay_ = rhs.preferredWay_;
    currentPassNumber_ = rhs.currentPassNumber_;
    memcpy(intParam_, rhs.intParam_, sizeof(intParam_));
    memcpy(dblParam_, rhs.dblParam_, sizeof(dblParam_));
    globalCuts_ = rhs.globalCuts_;
    delete globalConflictCuts_;
    globalConflictCuts_ = nullptr;
    int i;
    for (i = 0; i < numberCutGenerators_; i++) {
      delete generator_[i];
      delete virginGenerator_[i];
    }
    delete[] generator_;
    delete[] virginGenerator_;
    delete[] heuristic_;
    maximumWhich_ = rhs.maximumWhich_;
    delete[] whichGenerator_;
    whichGenerator_ = nullptr;
    if (maximumWhich_ && rhs.whichGenerator_)
      whichGenerator_ = CoinCopyOfArray(rhs.whichGenerator_, maximumWhich_);
    maximumRows_ = 0;
    currentDepth_ = 0;
    randomNumberGenerator_ = rhs.randomNumberGenerator_;
    workingBasis_ = CoinWarmStartBasis();
    for (i = 0; i < maximumStatistics_; i++)
      delete statistics_[i];
    delete[] statistics_;
    maximumStatistics_ = 0;
    statistics_ = nullptr;
    delete probingInfo_;
    probingInfo_ = nullptr;
    numberFixedAtRoot_ = rhs.numberFixedAtRoot_;
    numberFixedNow_ = rhs.numberFixedNow_;
    stoppedOnGap_ = rhs.stoppedOnGap_;
    eventHappened_ = rhs.eventHappened_;
    numberLongStrong_ = rhs.numberLongStrong_;
    numberOldActiveCuts_ = rhs.numberOldActiveCuts_;
    numberNewCuts_ = rhs.numberNewCuts_;
    resolveAfterTakeOffCuts_ = rhs.resolveAfterTakeOffCuts_;
    maximumNumberIterations_ = rhs.maximumNumberIterations_;
    continuousPriority_ = rhs.continuousPriority_;
    numberUpdateItems_ = rhs.numberUpdateItems_;
    maximumNumberUpdateItems_ = rhs.maximumNumberUpdateItems_;
    delete[] updateItems_;
    if (maximumNumberUpdateItems_) {
      updateItems_ = new CbcObjectUpdateData[maximumNumberUpdateItems_];
      for (i = 0; i < maximumNumberUpdateItems_; i++)
        updateItems_[i] = rhs.updateItems_[i];
    } else {
      updateItems_ = nullptr;
    }
    numberThreads_ = rhs.numberThreads_;
    threadMode_ = rhs.threadMode_;
    numberGlobalCutsIn_ = rhs.numberGlobalCutsIn_;
    roundIntVars_ = rhs.roundIntVars_;
    delete master_;
    master_ = nullptr;
    masterThread_ = nullptr;
    searchStrategy_ = rhs.searchStrategy_;
    strongStrategy_ = rhs.strongStrategy_;
    numberStrongIterations_ = rhs.numberStrongIterations_;
    strongInfo_[0] = rhs.strongInfo_[0];
    strongInfo_[1] = rhs.strongInfo_[1];
    strongInfo_[2] = rhs.strongInfo_[2];
    strongInfo_[3] = rhs.strongInfo_[3];
    strongInfo_[4] = rhs.strongInfo_[4];
    strongInfo_[5] = rhs.strongInfo_[5];
    strongInfo_[6] = rhs.strongInfo_[6];
    solverCharacteristics_ = nullptr;
    lastHeuristic_ = nullptr;
    numberCutGenerators_ = rhs.numberCutGenerators_;
    if (numberCutGenerators_) {
      generator_ = new CbcCutGenerator *[numberCutGenerators_];
      virginGenerator_ = new CbcCutGenerator *[numberCutGenerators_];
      int i;
      for (i = 0; i < numberCutGenerators_; i++) {
        generator_[i] = new CbcCutGenerator(*rhs.generator_[i]);
        virginGenerator_[i] = new CbcCutGenerator(*rhs.virginGenerator_[i]);
      }
    } else {
      generator_ = nullptr;
      virginGenerator_ = nullptr;
    }
    numberHeuristics_ = rhs.numberHeuristics_;
    if (numberHeuristics_) {
      heuristic_ = new CbcHeuristic *[numberHeuristics_];
      memcpy(heuristic_, rhs.heuristic_,
        numberHeuristics_ * sizeof(CbcHeuristic *));
    } else {
      heuristic_ = nullptr;
    }
    lastHeuristic_ = nullptr;
    if (eventHandler_)
      delete eventHandler_;
    if (rhs.eventHandler_) {
      eventHandler_ = rhs.eventHandler_->clone();
    } else {
      eventHandler_ = nullptr;
    }
    fastNodeDepth_ = rhs.fastNodeDepth_;
    nodeBoundProp_ = rhs.nodeBoundProp_;
    nodeBoundPropMaxDepth_ = rhs.nodeBoundPropMaxDepth_;
    nodeBoundPropMinDepth_ = rhs.nodeBoundPropMinDepth_;
    nodeBoundPropDepthInterval_ = rhs.nodeBoundPropDepthInterval_;
    diveMaxIterTree_ = rhs.diveMaxIterTree_;
    diveMaxIterRoot_ = rhs.diveMaxIterRoot_;
    strongBoostRows_ = rhs.strongBoostRows_;
    strongBoostSize_ = rhs.strongBoostSize_;
    cutPoolFilterSettings_ = rhs.cutPoolFilterSettings_;
    cutAdaptiveSkipSettings_ = rhs.cutAdaptiveSkipSettings_;
    if (ownObjects_) {
      for (i = 0; i < numberObjects_; i++)
        delete object_[i];
      delete[] object_;
      numberObjects_ = rhs.numberObjects_;
      if (numberObjects_) {
        object_ = new OsiObject *[numberObjects_];
        int i;
        for (i = 0; i < numberObjects_; i++)
          object_[i] = (rhs.object_[i])->clone();
      } else {
        object_ = nullptr;
      }
    } else {
      // assume will be redone
      numberObjects_ = 0;
      object_ = nullptr;
    }
    delete[] originalColumns_;
    if (rhs.originalColumns_) {
      int numberColumns = rhs.getNumCols();
      originalColumns_ = new int[numberColumns];
      memcpy(originalColumns_, rhs.originalColumns_,
        numberColumns * sizeof(int));
    } else {
      originalColumns_ = nullptr;
    }
    nodeCompare_ = rhs.nodeCompare_->clone();
    problemFeasibility_ = rhs.problemFeasibility_->clone();
    delete tree_;
    tree_ = rhs.tree_->clone();
    if (rhs.branchingMethod_)
      branchingMethod_ = rhs.branchingMethod_->clone();
    else
      branchingMethod_ = nullptr;
    delete branchingRanker_;
    branchingRanker_ = rhs.branchingRanker_
      ? new CbcBranchingRanker(*rhs.branchingRanker_) : nullptr;
    if (rhs.cutModifier_)
      cutModifier_ = rhs.cutModifier_->clone();
    else
      cutModifier_ = nullptr;

    if (strategy_)
      delete strategy_;
    if (rhs.strategy_)
      strategy_ = rhs.strategy_->clone();
    else
      strategy_ = nullptr;
    parentModel_ = rhs.parentModel_;
    appData_ = rhs.appData_;

    delete[] integerVariable_;
    numberIntegers_ = rhs.numberIntegers_;
    if (numberIntegers_) {
      integerVariable_ = new int[numberIntegers_];
      memcpy(integerVariable_, rhs.integerVariable_,
        numberIntegers_ * sizeof(int));
      integerInfo_ = CoinCopyOfArray(rhs.integerInfo_, rhs.getNumCols());
    } else {
      integerVariable_ = nullptr;
      integerInfo_ = nullptr;
    }
    if (rhs.hotstartSolution_) {
      int numberColumns = solver_->getNumCols();
      hotstartSolution_ = CoinCopyOfArray(rhs.hotstartSolution_, numberColumns);
      hotstartPriorities_ = CoinCopyOfArray(rhs.hotstartPriorities_, numberColumns);
    } else {
      hotstartSolution_ = nullptr;
      hotstartPriorities_ = nullptr;
    }
    numberRowsAtContinuous_ = rhs.numberRowsAtContinuous_;
    cutoffRowNumber_ = rhs.cutoffRowNumber_;
    maximumNumberCuts_ = rhs.maximumNumberCuts_;
    phase_ = rhs.phase_;
    currentNumberCuts_ = rhs.currentNumberCuts_;
    maximumDepth_ = rhs.maximumDepth_;
    keepNamesPreproc = rhs.keepNamesPreproc;
    mipStart_ = rhs.mipStart_;
    progressClockOrigin_ = rhs.progressClockOrigin_;
    progressClockOriginSet_ = rhs.progressClockOriginSet_;
    standaloneProgress_ = rhs.standaloneProgress_;
    standalonePreparation_ = rhs.standalonePreparation_;
    standaloneProgressConsumed_ = rhs.standaloneProgressConsumed_;
    standaloneProgressElapsed_ = rhs.standaloneProgressElapsed_;
    standaloneProgressModel_ = rhs.standaloneProgressModel_;
    if (standaloneProgress_)
      progressLastPrimal_ = rhs.progressLastPrimal_;
    preSearchProgress_ = rhs.preSearchProgress_;
    delete[] addedCuts_;
    delete[] walkback_;
    // These are only used as temporary arrays so need not be filled
    if (maximumNumberCuts_) {
      addedCuts_ = new CbcCountRowCut *[maximumNumberCuts_];
    } else {
      addedCuts_ = nullptr;
    }
    delete[] lastNodeInfo_;
    delete[] lastNumberCuts_;
    delete[] lastCut_;
    bestSolutionBasis_ = rhs.bestSolutionBasis_;
    nextRowCut_ = nullptr;
    currentNode_ = nullptr;
    if (maximumDepth_) {
      walkback_ = new CbcNodeInfo *[maximumDepth_];
      lastNodeInfo_ = new CbcNodeInfo *[maximumDepth_];
      memset(lastNodeInfo_, 0, maximumDepth_ * sizeof(CbcNodeInfo *));
      lastNumberCuts_ = new int[maximumDepth_];
      memset(lastNumberCuts_, 0, maximumDepth_ * sizeof(int));
    } else {
      walkback_ = nullptr;
      lastNodeInfo_ = nullptr;
      lastNumberCuts_ = nullptr;
    }
    maximumCuts_ = rhs.maximumCuts_;
    if (maximumCuts_) {
      lastCut_ = new const OsiRowCut *[maximumCuts_];
    } else {
      lastCut_ = nullptr;
    }
#ifdef CBC_HAS_NAUTY
    if (rhs.symmetryInfo_)
      symmetryInfo_ = new CbcSymmetry(*rhs.symmetryInfo_);
    else
      symmetryInfo_ = nullptr;
    if (rhs.rootSymmetryInfo_)
      rootSymmetryInfo_ = new CbcSymmetry(*rhs.rootSymmetryInfo_);
    else
      rootSymmetryInfo_ = nullptr;
#endif
    outputHandler_ = rhs.outputHandler_;
#ifdef CBC_PROBE_10
    depth10Probing_ = nullptr;
#endif
    synchronizeModel();
    cbcColLower_ = nullptr;
    cbcColUpper_ = nullptr;
    cbcRowLower_ = nullptr;
    cbcRowUpper_ = nullptr;
    cbcColSolution_ = nullptr;
    cbcRowPrice_ = nullptr;
    cbcReducedCost_ = nullptr;
    cbcRowActivity_ = nullptr;
  }
  return *this;
}
// Destructor
CbcModel::~CbcModel()
{
  if (defaultHandler_) {
    delete handler_;
    handler_ = nullptr;
  }
  delete tree_;
  tree_ = nullptr;
  if (modelOwnsSolver()) {
    delete solver_;
    solver_ = nullptr;
  }
  if (((fastNodeDepth_ >= 1000000 && fastNodeDepth_ < 1001000
         && numberObjects_)
        || (moreSpecialOptions_ & 33554432) != 0)
    && (specialOptions_ & 2048) == 0) {
    // delete object off end (guard against double-free in case branchAndBound
    // already deleted it and nulled the pointer)
    if (object_[numberObjects_])
      delete object_[numberObjects_];
    if ((moreSpecialOptions_ & 33554432) == 0)
      fastNodeDepth_ -= 1000000;
  }
  gutsOfDestructor();
  delete eventHandler_;
  eventHandler_ = nullptr;
#ifdef CBC_THREAD
  // Get rid of all threaded stuff
  delete master_;
#endif
}
// Clears out as much as possible (except solver)
void CbcModel::gutsOfDestructor()
{
  delete referenceSolver_;
  referenceSolver_ = nullptr;
  delete atSolutionSolver_;
  atSolutionSolver_ = nullptr;
  int i;
  for (i = 0; i < numberCutGenerators_; i++) {
    delete generator_[i];
    delete virginGenerator_[i];
  }
  delete[] generator_;
  delete[] virginGenerator_;
  generator_ = nullptr;
  virginGenerator_ = nullptr;
  for (i = 0; i < numberHeuristics_; i++)
    delete heuristic_[i];
  delete[] heuristic_;
  heuristic_ = nullptr;
  delete nodeCompare_;
  nodeCompare_ = nullptr;
  delete problemFeasibility_;
  problemFeasibility_ = nullptr;
  delete[] originalColumns_;
  originalColumns_ = nullptr;
  delete strategy_;
  delete[] updateItems_;
  updateItems_ = nullptr;
  numberUpdateItems_ = 0;
  maximumNumberUpdateItems_ = 0;
  gutsOfDestructor2();
}
// Clears out enough to reset CbcModel
void CbcModel::gutsOfDestructor2()
{
  delete[] integerInfo_;
  integerInfo_ = nullptr;
  delete[] integerVariable_;
  integerVariable_ = nullptr;
  int i;
  if (ownObjects_) {
    for (i = 0; i < numberObjects_; i++)
      delete object_[i];
    delete[] object_;
  }
  ownObjects_ = true;
  object_ = nullptr;
  numberIntegers_ = 0;
  numberObjects_ = 0;
  // Below here is whatever consensus is
  ownership_ = 0x80000000;
  delete branchingMethod_;
  branchingMethod_ = nullptr;
  delete branchingRanker_;
  branchingRanker_ = nullptr;
  delete cutModifier_;
  cutModifier_ = nullptr;
  topOfTree_ = nullptr;
  resetModel();
#ifdef CBC_HAS_NAUTY
  delete symmetryInfo_;
  symmetryInfo_ = nullptr;
  delete rootSymmetryInfo_;
  rootSymmetryInfo_ = nullptr;
#endif
#ifdef CBC_PROBE_10
  delete reinterpret_cast< depth10 * >(depth10Probing_);
  depth10Probing_ = nullptr;
#endif
}
// Clears out enough to reset CbcModel
void CbcModel::resetModel()
{
  delete emptyWarmStart_;
  emptyWarmStart_ = nullptr;
  delete continuousSolver_;
  continuousSolver_ = nullptr;
  numberSavedSolutions_ = 0;
  delete[] bestSolution_;
  bestSolution_ = nullptr;
  deleteSavedSolutionsArray(savedSolutions_, maximumSavedSolutions_);
  delete[] currentSolution_;
  currentSolution_ = nullptr;
  delete[] continuousSolution_;
  continuousSolution_ = nullptr;
  solverCharacteristics_ = nullptr;
  delete[] usedInSolution_;
  usedInSolution_ = nullptr;
  testSolution_ = nullptr;
  lastHeuristic_ = nullptr;
  delete[] addedCuts_;
  addedCuts_ = nullptr;
  nextRowCut_ = nullptr;
  currentNode_ = nullptr;
  delete[] walkback_;
  walkback_ = nullptr;
  delete[] lastNodeInfo_;
  lastNodeInfo_ = nullptr;
  delete[] lastNumberCuts_;
  lastNumberCuts_ = nullptr;
  delete[] lastCut_;
  lastCut_ = nullptr;
  delete[] whichGenerator_;
  whichGenerator_ = nullptr;
  for (int i = 0; i < maximumStatistics_; i++)
    delete statistics_[i];
  delete[] statistics_;
  statistics_ = nullptr;
  maximumDepthActual_ = 0;
  numberDJFixed_ = 0.0;
  if (probingInfo_) {
    delete probingInfo_;
    probingInfo_ = nullptr;
    if (!generator_)
      numberCutGenerators_ = 0;
    // also get rid of cut generator
    int n = 0;
    for (int i = 0; i < numberCutGenerators_; i++) {
      CglImplication *cutGen;
      cutGen = dynamic_cast< CglImplication * >(generator_[i]->generator());
      if (!cutGen) {
        generator_[n] = generator_[i];
        virginGenerator_[n] = virginGenerator_[i];
        n++;
      } else {
        cutGen->setProbingInfo(nullptr);
        delete generator_[i];
        cutGen = dynamic_cast< CglImplication * >(virginGenerator_[i]->generator());
        assert(cutGen);
        cutGen->setProbingInfo(nullptr);
        delete virginGenerator_[i];
      }
    }
    numberCutGenerators_ = n;
  }
  maximumStatistics_ = 0;
  delete[] analyzeResults_;
  analyzeResults_ = nullptr;
  bestObjective_ = COIN_DBL_MAX;
  bestPossibleObjective_ = COIN_DBL_MAX;
  sumChangeObjective1_ = 0.0;
  sumChangeObjective2_ = 0.0;
  numberSolutions_ = 0;
  incumbentCount_ = 0;
  stateOfSearch_ = 0;
  delete[] hotstartSolution_;
  hotstartSolution_ = nullptr;
  delete[] hotstartPriorities_;
  hotstartPriorities_ = nullptr;
  numberHeuristicSolutions_ = 0;
  numberNodes_ = 0;
  lastNodeImprovingFeasSol_ = -1;
  lastTimeImprovingFeasSol_ = 0;
  numberNodes2_ = 0;
  numberIterations_ = 0;
  numberSolves_ = 0;
  status_ = -1;
  secondaryStatus_ = -1;
  maximumNumberCuts_ = 0;
  phase_ = 0;
  currentNumberCuts_ = 0;
  maximumDepth_ = 0;
  nextRowCut_ = nullptr;
  currentNode_ = nullptr;
  // clear out tree
  if (tree_ && tree_->size())
    tree_->cleanTree(this, -1.0e100, bestPossibleObjective_);
  subTreeModel_ = nullptr;
  heuristicModel_ = nullptr;
  numberStoppedSubTrees_ = 0;
  numberInfeasibleNodes_ = 0;
  numberGlobalViolations_ = 0;
  numberExtraIterations_ = 0;
  numberExtraNodes_ = 0;
  numberFathoms_ = 0;
  continuousObjective_ = 0.0;
  originalContinuousObjective_ = 0.0;
  continuousInfeasibilities_ = 0;
  numberFixedAtRoot_ = 0;
  numberFixedNow_ = 0;
  stoppedOnGap_ = false;
  eventHappened_ = false;
  numberLongStrong_ = 0;
  numberOldActiveCuts_ = 0;
  numberNewCuts_ = 0;
  searchStrategy_ = -1;
  strongStrategy_ = 0;
  numberStrongIterations_ = 0;
  // Parameters which need to be reset
  setCutoff(COIN_DBL_MAX);
  dblParam_[CbcCutoffIncrement] = 1e-4;
  dblParam_[CbcCurrentCutoff] = 1.0e100;
  dblParam_[CbcCurrentObjectiveValue] = 1.0e100;
  dblParam_[CbcCurrentMinimizationObjectiveValue] = 1.0e100;
  delete globalConflictCuts_;
  globalConflictCuts_ = nullptr;
}
/* Most of copy constructor
      mode - 0 copy but don't delete before
             1 copy and delete before
             2 copy and delete before (but use virgin generators)
*/
void CbcModel::gutsOfCopy(const CbcModel &rhs, int mode)
{
  if (mode) {
    delete[] bestSolution_;
    bestSolution_ = nullptr;
    deleteSavedSolutionsArray(savedSolutions_, maximumSavedSolutions_);
  }
  minimumDrop_ = rhs.minimumDrop_;
  rootCutDropPatience_ = rhs.rootCutDropPatience_;
  specialOptions_ = rhs.specialOptions_;
  moreSpecialOptions_ = rhs.moreSpecialOptions_;
  moreSpecialOptions2_ = rhs.moreSpecialOptions2_;
  hasNonCbcObjects_ = rhs.hasNonCbcObjects_;
  numberStrong_ = rhs.numberStrong_;
  numberBeforeTrust_ = rhs.numberBeforeTrust_;
  numberPenalties_ = rhs.numberPenalties_;
  printFrequency_ = rhs.printFrequency_;
  secsPrintFrequency_ = rhs.secsPrintFrequency_;
  fastNodeDepth_ = rhs.fastNodeDepth_;
  nodeBoundProp_ = rhs.nodeBoundProp_;
  nodeBoundPropMaxDepth_ = rhs.nodeBoundPropMaxDepth_;
  nodeBoundPropMinDepth_ = rhs.nodeBoundPropMinDepth_;
  nodeBoundPropDepthInterval_ = rhs.nodeBoundPropDepthInterval_;
  diveMaxIterTree_ = rhs.diveMaxIterTree_;
  diveMaxIterRoot_ = rhs.diveMaxIterRoot_;
  strongBoostRows_ = rhs.strongBoostRows_;
  strongBoostSize_ = rhs.strongBoostSize_;
  cutPoolFilterSettings_ = rhs.cutPoolFilterSettings_;
  cutAdaptiveSkipSettings_ = rhs.cutAdaptiveSkipSettings_;
  howOftenGlobalScan_ = rhs.howOftenGlobalScan_;
  maximumCutPassesAtRoot_ = rhs.maximumCutPassesAtRoot_;
  maximumCutPasses_ = rhs.maximumCutPasses_;
  stopCutsDepth_ = rhs.stopCutsDepth_;
  randomSeed_ = rhs.randomSeed_;
  solverRandomSeed_ = rhs.solverRandomSeed_;
  multipleRootTries_ = rhs.multipleRootTries_;
  preferredWay_ = rhs.preferredWay_;
  resolveAfterTakeOffCuts_ = rhs.resolveAfterTakeOffCuts_;
  maximumNumberIterations_ = rhs.maximumNumberIterations_;
  numberSavedSolutions_ = rhs.numberSavedSolutions_;
  maximumSavedSolutions_ = rhs.maximumSavedSolutions_;
  savedSolutions_ = copySavedSolutionsArray(rhs.savedSolutions_,
    rhs.numberSavedSolutions_, maximumSavedSolutions_, solver_->getNumCols());
  continuousPriority_ = rhs.continuousPriority_;
  numberThreads_ = rhs.numberThreads_;
  sppGraspRootSequence_ = rhs.sppGraspRootSequence_;
  sppGraspStagedWorkEnabled_ = rhs.sppGraspStagedWorkEnabled_;
  sppGraspStagedWorkTotal_ = rhs.sppGraspStagedWorkTotal_;
  sppGraspStagedWorkUsed_ = rhs.sppGraspStagedWorkUsed_;
  sppGraspStagedSecondPassDone_ = rhs.sppGraspStagedSecondPassDone_;
  sppGraspPumpGuide_ = rhs.sppGraspPumpGuide_;
  sppGraspFpumpOnlyWithoutIncumbent_ =
    rhs.sppGraspFpumpOnlyWithoutIncumbent_;
  threadMode_ = rhs.threadMode_;
  numberGlobalCutsIn_ = rhs.numberGlobalCutsIn_;
  roundIntVars_ = rhs.roundIntVars_;
  delete master_;
  master_ = nullptr;
  masterThread_ = nullptr;
  memcpy(intParam_, rhs.intParam_, sizeof(intParam_));
  memcpy(dblParam_, rhs.dblParam_, sizeof(dblParam_));
  int i;
  if (mode) {
    for (i = 0; i < numberCutGenerators_; i++) {
      delete generator_[i];
      delete virginGenerator_[i];
    }
    delete[] generator_;
    delete[] virginGenerator_;
    for (i = 0; i < numberHeuristics_; i++) {
      delete heuristic_[i];
    }
    delete[] heuristic_;
    delete eventHandler_;
    delete branchingMethod_;
  }
  numberCutGenerators_ = rhs.numberCutGenerators_;
  if (numberCutGenerators_) {
    generator_ = new CbcCutGenerator *[numberCutGenerators_];
    virginGenerator_ = new CbcCutGenerator *[numberCutGenerators_];
    int i;
    for (i = 0; i < numberCutGenerators_; i++) {
      if (mode < 2) {
        generator_[i] = new CbcCutGenerator(*rhs.generator_[i]);
      } else {
        generator_[i] = new CbcCutGenerator(*rhs.virginGenerator_[i]);
        // But copy across maximumTries and switches
        generator_[i]->setMaximumTries(rhs.generator_[i]->maximumTries());
        generator_[i]->setRootCallPeriod(rhs.generator_[i]->rootCallPeriod());
        generator_[i]->setSwitches(rhs.generator_[i]->switches());
        // Also carry across the adaptive root cut-generator skip's runtime
        // state (see CbcModel::serialCuts()) -- otherwise a generator that
        // had already proven itself expensive/ineffectual and backed off
        // (e.g. boundStallAware() LandP/GMI/RedSplit2) gets a completely
        // clean slate on a reduced-cost-fixing restart (this rebuilds
        // generator_[i] from the pristine virginGenerator_[i], which has
        // never been through a single cut pass) and fires unconditionally
        // again for several passes before re-accumulating enough misses to
        // re-enter backoff, silently repeating the exact cost this
        // mechanism exists to avoid.
        generator_[i]->setNumberConsecutiveMisses(
          rhs.generator_[i]->numberConsecutiveMisses());
        generator_[i]->setRetryPeriod(rhs.generator_[i]->retryPeriod());
        if (rhs.generator_[i]->nextRetryPass() > 0) {
          // Old model was already skipping this generator on backoff --
          // pass numbering restarts at 0 in the new root, so re-express
          // the remaining skip as a fresh backoff window of the same
          // width rather than copying the old (now meaningless) absolute
          // pass number.
          generator_[i]->setNextRetryPass(
            std::max(1, generator_[i]->retryPeriod()));
        }
      }
      virginGenerator_[i] = new CbcCutGenerator(*rhs.virginGenerator_[i]);
    }
  } else {
    generator_ = nullptr;
    virginGenerator_ = nullptr;
  }
  numberHeuristics_ = rhs.numberHeuristics_;
  if (numberHeuristics_) {
    heuristic_ = new CbcHeuristic *[numberHeuristics_];
    int i;
    for (i = 0; i < numberHeuristics_; i++) {
      heuristic_[i] = rhs.heuristic_[i]->clone();
    }
  } else {
    heuristic_ = nullptr;
  }
  if (rhs.eventHandler_)
    eventHandler_ = rhs.eventHandler_->clone();
  else
    eventHandler_ = nullptr;
  if (rhs.branchingMethod_)
    branchingMethod_ = rhs.branchingMethod_->clone();
  else
    branchingMethod_ = nullptr;
  branchingRanker_ = rhs.branchingRanker_
    ? new CbcBranchingRanker(*rhs.branchingRanker_) : nullptr;
  messageHandler()->setLogLevel(rhs.messageHandler()->logLevel());
  whenCuts_ = rhs.whenCuts_;
#ifdef CBC_HAS_NAUTY // better to do again
  symmetryInfo_ = nullptr;
  rootSymmetryInfo_ = nullptr;
#endif
#ifdef CBC_PROBE_10
  delete reinterpret_cast< depth10 * >(depth10Probing_);
  depth10Probing_ = nullptr;
#endif
  synchronizeModel();
}
// Move status, nodes etc etc across
void CbcModel::moveInfo(const CbcModel &rhs)
{
  bestObjective_ = rhs.bestObjective_;
  bestPossibleObjective_ = rhs.bestPossibleObjective_;
  numberSolutions_ = rhs.numberSolutions_;
  incumbentCount_.store(rhs.incumbentCount_.load(std::memory_order_relaxed),
    std::memory_order_relaxed);
  numberHeuristicSolutions_ = rhs.numberHeuristicSolutions_;
  numberNodes_ = rhs.numberNodes_;
  lastNodeImprovingFeasSol_ = rhs.lastNodeImprovingFeasSol_;
  lastTimeImprovingFeasSol_ = rhs.lastTimeImprovingFeasSol_;
  numberNodes2_ = rhs.numberNodes2_;
  numberIterations_ = rhs.numberIterations_;
  numberSolves_ = rhs.numberSolves_;
  status_ = rhs.status_;
  secondaryStatus_ = rhs.secondaryStatus_;
  numberStoppedSubTrees_ = rhs.numberStoppedSubTrees_;
  numberInfeasibleNodes_ = rhs.numberInfeasibleNodes_;
  continuousObjective_ = rhs.continuousObjective_;
  originalContinuousObjective_ = rhs.originalContinuousObjective_;
  continuousInfeasibilities_ = rhs.continuousInfeasibilities_;
  numberFixedAtRoot_ = rhs.numberFixedAtRoot_;
  numberFixedNow_ = rhs.numberFixedNow_;
  stoppedOnGap_ = rhs.stoppedOnGap_;
  eventHappened_ = rhs.eventHappened_;
  numberLongStrong_ = rhs.numberLongStrong_;
  numberStrongIterations_ = rhs.numberStrongIterations_;
  strongInfo_[0] = rhs.strongInfo_[0];
  strongInfo_[1] = rhs.strongInfo_[1];
  strongInfo_[2] = rhs.strongInfo_[2];
  strongInfo_[3] = rhs.strongInfo_[3];
  strongInfo_[4] = rhs.strongInfo_[4];
  strongInfo_[5] = rhs.strongInfo_[5];
  strongInfo_[6] = rhs.strongInfo_[6];
  numberRowsAtContinuous_ = rhs.numberRowsAtContinuous_;
  cutoffRowNumber_ = rhs.cutoffRowNumber_;
  maximumDepth_ = rhs.maximumDepth_;
  numberExtraNodes_ = rhs.numberExtraNodes_;
  numberExtraIterations_ = rhs.numberExtraIterations_;
  numberFathoms_ = rhs.numberFathoms_;
}
// Save a copy of the current solver so can be reset to
void CbcModel::saveReferenceSolver()
{
  delete referenceSolver_;
  referenceSolver_ = solver_->clone();
}

// Uses a copy of reference solver to be current solver
void CbcModel::resetToReferenceSolver()
{
  delete solver_;
  solver_ = referenceSolver_->clone();
  // clear many things
  gutsOfDestructor2();
  // Reset cutoff
  // Solvers know about direction
  double direction = solver_->getObjSenseInCbc();
  double value;
  solver_->getDblParam(OsiDualObjectiveLimit, value);
  setCutoff(value * direction);
}

// Are there a numerical difficulties?
bool CbcModel::isAbandoned() const { return status_ == 2; }
// Is optimality proven?
bool CbcModel::isProvenOptimal() const
{
  if (!status_ && bestObjective_ < 1.0e30)
    return true;
  else
    return false;
}
// Is  infeasiblity proven (or none better than cutoff)?
bool CbcModel::isProvenInfeasible() const
{
  if (!status_ && (bestObjective_ >= 1.0e30 && (secondaryStatus_ == 0 || secondaryStatus_ == 1)))
    return true;
  else
    return false;
}
// Was continuous solution unbounded
bool CbcModel::isContinuousUnbounded() const
{
  if (!status_ && secondaryStatus_ == 7)
    return true;
  else
    return false;
}
// Was continuous solution unbounded
bool CbcModel::isProvenDualInfeasible() const
{
  if (!status_ && secondaryStatus_ == 7)
    return true;
  else
    return false;
}
// Node limit reached?
bool CbcModel::isNodeLimitReached() const
{
  if (intParam_[CbcMaxNumNode] == COIN_INT_MAX)
    return false;
  else
    return numberNodes_+numberExtraNodes_ >= intParam_[CbcMaxNumNode];
}
// Memory limit reached? (only meaningful during branch and bound)
bool CbcModel::isMemoryLimitReached() const
{
  return checkMemoryLimit(nullptr);
}

bool CbcModel::checkMemoryLimit(int *checkInterval) const
{
  double maxMemory = dblParam_[CbcMaxMemory];
  // Avoid repeated OS queries with plenty of headroom, but check every
  // search iteration near the limit regardless of model size.
  if (checkInterval)
    *checkInterval = 100;
  // Sentinel value (see cbcDefaultMaxMemoryBytes()) meaning "not checked".
  if (maxMemory > 0.99e100)
    return false;
  if (parentModel_)
    maxMemory = std::min(maxMemory, parentModel_->dblParam_[CbcMaxMemory]);
  size_t currentUsage = CoinGetCurrentMemUsage();
  // 0 means the current usage could not be determined on this platform;
  // in that case we can't meaningfully compare against the limit.
  if (currentUsage == 0)
    return false;
  const double usage = static_cast< double >(currentUsage);
  if (checkInterval && (usage >= 0.9 * maxMemory || maxMemory - usage <= 16 * 1024 * 1024))
    *checkInterval = 1;
  bool hitMaxMemory = (usage >= maxMemory);
  if (hitMaxMemory) {
    // Set eventHappened_ so will by-pass as much stuff as possible
    eventHappened_ = true;
    if (parentModel_) {
      // need to set stuff
      parentModel_->sayEventHappened();
    }
  }
  return hitMaxMemory;
}
// Time limit reached?
bool CbcModel::isSecondsLimitReached() const
{
  if (status_ == 1 && secondaryStatus_ == 4)
    return true;
  else
    return false;
}
// Solution limit reached?
bool CbcModel::isSolutionLimitReached() const
{
  return numberSolutions_ >= intParam_[CbcMaxNumSol];
}
// Set language
void CbcModel::newLanguage(CoinMessages::Language language)
{
  messages_ = CbcMessage(language);
}
void CbcModel::setNumberStrong(int number)
{
  if (number < 0)
    numberStrong_ = 0;
  else
    numberStrong_ = number;
}
void CbcModel::setNumberBeforeTrust(int number)
{
  if (number < -3) {
    numberBeforeTrust_ = 0;
  } else {
    numberBeforeTrust_ = number;
    // numberStrong_ = std::max(numberStrong_,1);
  }
}
void CbcModel::setNumberPenalties(int number)
{
  if (number <= 0) {
    numberPenalties_ = 0;
  } else {
    numberPenalties_ = number;
  }
}
void CbcModel::setPenaltyScaleFactor(double value)
{
  if (value <= 0) {
    penaltyScaleFactor_ = 3.0;
  } else {
    penaltyScaleFactor_ = value;
  }
}
void CbcModel::setHowOftenGlobalScan(int number)
{
  if (number < -1)
    howOftenGlobalScan_ = 0;
  else
    howOftenGlobalScan_ = number;
}

// Add one generator
void CbcModel::addCutGenerator(CglCutGenerator *generator, int howOften,
  const char *name, bool normal, bool atSolution,
  bool whenInfeasible, int howOftenInSub,
  int whatDepth, int whatDepthInSub)
{
  CbcCutGenerator **temp = generator_;
  generator_ = new CbcCutGenerator *[numberCutGenerators_ + 1];
  if (temp != nullptr) {
    memcpy(generator_, temp, numberCutGenerators_ * sizeof(CbcCutGenerator *));
    delete[] temp;
  }
  generator_[numberCutGenerators_] = new CbcCutGenerator(
    this, generator, howOften, name, normal, atSolution, whenInfeasible,
    howOftenInSub, whatDepth, whatDepthInSub);
  // and before any changes
  temp = virginGenerator_;
  virginGenerator_ = new CbcCutGenerator *[numberCutGenerators_ + 1];
  if (numberCutGenerators_ > 0)
    memcpy(virginGenerator_, temp,
      numberCutGenerators_ * sizeof(CbcCutGenerator *));
  delete[] temp;
  virginGenerator_[numberCutGenerators_++] = new CbcCutGenerator(
    this, generator, howOften, name, normal, atSolution, whenInfeasible,
    howOftenInSub, whatDepth, whatDepthInSub);
}
// Add one heuristic
void CbcModel::addHeuristic(CbcHeuristic *generator, const char *name,
  int before)
{
  CbcHeuristic **temp = heuristic_;
  heuristic_ = new CbcHeuristic *[numberHeuristics_ + 1];
  if (temp != nullptr) {
    memcpy(heuristic_, temp, numberHeuristics_ * sizeof(CbcHeuristic *));
    delete[] temp;
  }
  int where;
  if (before < 0 || before >= numberHeuristics_) {
    where = numberHeuristics_;
  } else {
    // move up
    for (int i = numberHeuristics_; i > before; i--)
      heuristic_[i] = heuristic_[i - 1];
    where = before;
  }
  heuristic_[where] = generator->clone();
  if (name)
    heuristic_[where]->setHeuristicName(name);
#ifndef SAME_HEURISTIC_SEED
  heuristic_[where]->setSeed(987654321 + where);
#else
  heuristic_[where]->setSeed(987654321);
#endif
  numberHeuristics_++;
}

/*
  The last subproblem handled by the solver is not necessarily related to the
  one being recreated, so the first action is to remove all cuts from the
  constraint system.  Next, traverse the tree from node to the root to
  determine the basis size required for this subproblem and create an empty
  basis with the right capacity.  Finally, traverse the tree from root to
  node, adjusting bounds in the constraint system, adjusting the basis, and
  collecting the cuts that must be added to the constraint system.
  applyToModel does the heavy lifting.

  addCuts1 is used in contexts where all that's desired is the list of cuts:
  the node is already fathomed, and we're collecting cuts so that we can
  adjust reference counts as we prune nodes. Arguably the two functions
  should be separated. The culprit is applyToModel, which performs cut
  collection and model adjustment.

  Certainly in the contexts where all we need is a list of cuts, there's no
  point in passing in a valid basis --- an empty basis will do just fine.
*/
bool CbcModel::addCuts1(CbcNode *node, CoinWarmStartBasis *&lastws)
{
  int nNode = 0;
  CbcNodeInfo *nodeInfo = node->nodeInfo();
  int numberColumns = getNumCols();

  /*
      Accumulate the path from node to the root in walkback_, and accumulate a
      cut count in currentNumberCuts.

      original comment: when working then just unwind until where new node joins
      old node (for cuts?)
    */
  int currentNumberCuts = 0;
  while (nodeInfo) {
    // printf("nNode = %d, nodeInfo = %x\n",nNode,nodeInfo);
    walkback_[nNode++] = nodeInfo;
    currentNumberCuts += nodeInfo->numberCuts();
    nodeInfo = nodeInfo->parent();
    if (nNode == maximumDepth_) {
      redoWalkBack();
    }
  }
  resizeWhichGenerator(currentNumberCuts_, currentNumberCuts);
  currentNumberCuts_ = currentNumberCuts;
  if (currentNumberCuts > maximumNumberCuts_) {
    maximumNumberCuts_ = currentNumberCuts;
    delete[] addedCuts_;
    addedCuts_ = new CbcCountRowCut *[maximumNumberCuts_];
  }
  /*
      This last bit of code traverses the path collected in walkback_ from the
      root back to node. At the end of the loop,
       * lastws will be an appropriate basis for node;
       * variable bounds in the constraint system will be set to be correct for
         node; and
       * addedCuts_ will be set to a list of cuts that need to be added to the
         constraint system at node.
      applyToModel does all the heavy lifting.
    */
  bool sameProblem = false;
  if ((specialOptions_ & 4096) == 0) {
    int nDel = 0;
    int nAdd = 0;
    int n = std::min(lastDepth_, nNode);
    int i;
    int difference = lastDepth_ - nNode;
    int iZ = lastDepth_;
    int iN = 0;
    // Last is reversed to minimize copying
    if (difference > 0) {
      for (i = 0; i < difference; i++) {
        // delete rows
        nDel += lastNumberCuts_[--iZ];
      }
    } else if (difference < 0) {
      for (i = 0; i < -difference; i++) {
        // add rows
        nAdd += walkback_[i]->numberCuts();
      }
      iN = -difference;
    }
    for (i = 0; i < n; i++) {
      iZ--;
      if (lastNodeInfo_[iZ] == walkback_[iN]) {
        break;
      } else {
        // delete rows
        nDel += lastNumberCuts_[iZ];
        // add rows
        nAdd += walkback_[iN++]->numberCuts();
      }
    }
    assert(i < n || lastDepth_ == 0);
    // printf("lastDepth %d thisDepth %d match at %d, rows+-= %d %d\n",
    //   lastDepth_,nNode,n-i,nAdd,nDel);
    sameProblem = (!nAdd) && (!nDel);
    if (lastDepth_) {
      while (iN >= 0) {
        lastNumberCuts_[iZ] = walkback_[iN]->numberCuts();
        lastNodeInfo_[iZ++] = walkback_[iN--];
      }
    } else {
      lastNumberCuts_[0] = walkback_[0]->numberCuts();
      lastNodeInfo_[0] = walkback_[0];
    }
    lastDepth_ = nNode;
  }
  currentDepth_ = nNode;
  /*
      Remove all cuts from the constraint system.
      (original comment includes ``see note below for later efficiency'', but
      the reference isn't clear to me).
    */
  /*
      Create an empty basis with sufficient capacity for the constraint system
      we'll construct: original system plus cuts. Make sure we have capacity to
      record those cuts in addedCuts_.

      The method of adjusting the basis at a FullNodeInfo object (the root, for
      example) is to use a copy constructor to duplicate the basis held in the
      nodeInfo, then resize it and return the new basis object. Guaranteed,
      lastws will point to a different basis when it returns. We pass in a basis
      because we need the parameter to return the allocated basis, and it's an
      easy way to pass in the size. But we take a hit for memory allocation.
    */
  if (lastws)
    lastws->setSize(numberColumns, numberRowsAtContinuous_ + currentNumberCuts);
  currentNumberCuts = 0;
  while (nNode) {
    --nNode;
    walkback_[nNode]->applyToModel(this, lastws, addedCuts_, currentNumberCuts);
  }
#ifndef NDEBUG
  if (lastws && !lastws->fullBasis()) {
#ifdef COIN_DEVELOP
    printf("******* bad basis\n");
#endif
    int numberRows = lastws->getNumArtificial();
    int i;
    for (i = 0; i < numberRows; i++)
      lastws->setArtifStatus(i, CoinWarmStartBasis::basic);
    int numberColumns = lastws->getNumStructural();
    for (i = 0; i < numberColumns; i++) {
      if (lastws->getStructStatus(i) == CoinWarmStartBasis::basic)
        lastws->setStructStatus(i, CoinWarmStartBasis::atLowerBound);
    }
  }
#endif
  return sameProblem;
}

/*
  adjustCuts might be a better name: If the node is feasible, we sift through
  the cuts collected by addCuts1, add the ones that are tight and omit the
  ones that are loose. If the node is infeasible, we just adjust the
  reference counts to reflect that we're about to prune this node and its
  descendants.
*/
int CbcModel::addCuts(CbcNode *node, CoinWarmStartBasis *&lastws)
{
  /*
      addCuts1 performs step 1 of restoring the subproblem at this node; see the
      comments there.
    */
  bool sameProblem = addCuts1(node, lastws);
  int i;
  int numberColumns = getNumCols();
  if (solver_->getNumRows() > maximumRows_) {
    maximumRows_ = solver_->getNumRows();
    workingBasis_.resize(maximumRows_, numberColumns);
  }
  CbcNodeInfo *nodeInfo = node->nodeInfo();
  double cutoff = getCutoff();
  int currentNumberCuts = currentNumberCuts_;
  /*
      If the node can't be fathomed by bound, reinstall tight cuts in the
      constraint system. Even if there are no cuts, we'll want to set the
      reconstructed basis in the solver.
    */
  if (node->objectiveValue() < cutoff || numberThreads_) {
    // #   define CBC_CHECK_BASIS
#ifdef CBC_CHECK_BASIS
    printf("addCuts: expanded basis; rows %d+%d\n", numberRowsAtContinuous_,
      currentNumberCuts);
    lastws->print();
#endif
    /*
          Adjust the basis and constraint system so that we retain only active
       cuts. There are three steps: 1) Scan the basis. Sort the cuts into
       effective cuts to be kept and loose cuts to be dropped. 2) Drop the loose
       cuts and resize the basis to fit. 3) Install the tight cuts in the
       constraint system (applyRowCuts) and and install the basis
       (setWarmStart). Use of compressRows conveys we're compressing the basis
       and not just tweaking the artificialStatus_ array.
        */
    if (currentNumberCuts > 0) {
      int numberToAdd = 0;
      const OsiRowCut **addCuts;
      int numberToDrop = 0;
      int *cutsToDrop;
      addCuts = new const OsiRowCut *[currentNumberCuts];
      cutsToDrop = new int[currentNumberCuts];
      assert(currentNumberCuts + numberRowsAtContinuous_ <= lastws->getNumArtificial());
      assert(currentNumberCuts <= maximumWhich_); // we will read from
                                                  // whichGenerator_[0..currentNumberCuts-1] below,
                                                  // so should have all these entries
      for (i = 0; i < currentNumberCuts; i++) {
        CoinWarmStartBasis::Status status = lastws->getArtifStatus(i + numberRowsAtContinuous_);
        if (addedCuts_[i] && (status != CoinWarmStartBasis::basic || (addedCuts_[i]->effectiveness() > 1.0e10 && !addedCuts_[i]->canDropCut(solver_, i + numberRowsAtContinuous_)))) {
#ifdef CHECK_CUT_COUNTS
          printf("Using cut %d %x as row %d\n", i, addedCuts_[i],
            numberRowsAtContinuous_ + numberToAdd);
#endif
          assert(i < maximumWhich_);
          whichGenerator_[numberToAdd] = whichGenerator_[i];
          addCuts[numberToAdd++] = addedCuts_[i];
#ifdef CHECK_KNOWN_SOLUTION
          if ((specialOptions_ & 1) != 0) {
            const OsiRowCutDebugger *debugger = solver_->getRowCutDebugger();
            if (debugger)
              CoinAssert(!debugger->invalidCut(*addedCuts_[i]));
          }
#endif
        } else {
#ifdef CHECK_CUT_COUNTS
          printf("Dropping cut %d %x\n", i, addedCuts_[i]);
#endif
          addedCuts_[i] = nullptr;
          cutsToDrop[numberToDrop++] = numberRowsAtContinuous_ + i;
        }
      }
      assert(lastws->fullBasis());
      int numberRowsNow = numberRowsAtContinuous_ + numberToAdd;
      lastws->compressRows(numberToDrop, cutsToDrop);
      lastws->resize(numberRowsNow, numberColumns);
      // Take out as local search can give bad basisassert
      // (lastws->fullBasis());
      bool canMissStuff = false;
      if ((specialOptions_ & 4096) == 0) {
        bool redoCuts = true;
        if (std::abs(lastNumberCuts2_ - numberToAdd) < 5) {
          int numberToCheck = std::min(lastNumberCuts2_, numberToAdd);
          int i1 = 0;
          int i2 = 0;
          int nDiff = 0;
          // int nSame = 0;
          if (lastNumberCuts2_ == numberToAdd) {
            for (int i = 0; i < numberToCheck; i++) {
              if (lastCut_[i1++] != addCuts[i2++]) {
                nDiff++;
              } else {
                // nSame++;
              }
            }
          } else if (lastNumberCuts2_ > numberToAdd) {
            int nDiff2 = lastNumberCuts2_ - numberToAdd;
            for (int i = 0; i < numberToCheck; i++) {
              if (lastCut_[i1] != addCuts[i2]) {
                nDiff++;
                while (nDiff2) {
                  i1++;
                  nDiff2--;
                  if (lastCut_[i1] == addCuts[i2]) {
                    // nSame++;
                    break;
                  } else {
                    nDiff++;
                  }
                }
              } else {
                // nSame++;
              }
            }
            nDiff += nDiff2;
          } else {
            int nDiff2 = numberToAdd - lastNumberCuts2_;
            for (int i = 0; i < numberToCheck; i++) {
              if (lastCut_[i1] != addCuts[i2]) {
                nDiff++;
                while (nDiff2) {
                  i2++;
                  nDiff2--;
                  if (lastCut_[i1] == addCuts[i2]) {
                    // nSame++;
                    break;
                  } else {
                    nDiff++;
                  }
                }
              } else {
                // nSame++;
              }
            }
            nDiff += nDiff2;
          }
          canMissStuff = !nDiff && sameProblem;
          // But only if number of rows looks OK
          if (numberRowsAtContinuous_ + numberToAdd != solver_->getNumRows())
            canMissStuff = false;
        } else {
          // printf("add now %d add last %d
          // NO2\n",numberToAdd,lastNumberCuts2_);
        }
        assert(lastws->fullBasis() && numberRowsAtContinuous_ + numberToAdd == numberRowsNow);
        if (redoCuts) {
          if (numberToAdd > maximumCuts_) {
            delete[] lastCut_;
            maximumCuts_ = 2 * numberToAdd + 10;
            lastCut_ = new const OsiRowCut *[maximumCuts_];
          }
          lastNumberCuts2_ = numberToAdd;
          for (int i = 0; i < numberToAdd; i++)
            lastCut_[i] = addCuts[i];
        }
      }
      if (!canMissStuff) {
        // if (canMissStuff)
        // solver_->writeMps("before");
        // printf("Not Skipped\n");
        // int n1=solver_->getNumRows();
        if ((specialOptions_ & 4096) == 0) {
          solver_->restoreBaseModel(numberRowsAtContinuous_);
        } else {
          // *** Fix later
          int numberCuts = solver_->getNumRows() - numberRowsAtContinuous_;
          int *which = new int[numberCuts];
          for (i = 0; i < numberCuts; i++)
            which[i] = i + numberRowsAtContinuous_;
          solver_->deleteRows(numberCuts, which);
          delete[] which;
        }
#ifdef CHECK_KNOWN_SOLUTION
        if ((specialOptions_ & 1) != 0) {
          const OsiRowCutDebugger *debugger = solver_->getRowCutDebugger();
          if (debugger) {
            for (int j = 0; j < numberToAdd; j++)
              CoinAssert(!debugger->invalidCut(*addCuts[j]));
            // addCuts[j]->print();
          }
        }
#endif
        solver_->applyRowCuts(numberToAdd, addCuts);
      }
#ifdef CBC_CHECK_BASIS
      printf("addCuts: stripped basis; rows %d + %d\n", numberRowsAtContinuous_,
        numberToAdd);
      lastws->print();
#endif
      delete[] addCuts;
      delete[] cutsToDrop;
    }
    /*
          Set the basis in the solver.
        */
    solver_->setWarmStart(lastws);
    /*
          Clean up and we're out of here.
        */
    numberNodes_++;
    return 0;
  }
  /*
      This node has been fathomed by bound as we try to revive it out of the
     live set. Adjust the cut reference counts to reflect that we no longer need
     to explore the remaining branch arms, hence they will no longer reference
     any cuts. Cuts whose reference count falls to zero are deleted.
    */
  else {
    int i;
    if (currentNumberCuts) {
      lockThread();
      int numberLeft = nodeInfo->numberBranchesLeft();
      for (i = 0; i < currentNumberCuts; i++) {
        if (addedCuts_[i]) {
          if (!addedCuts_[i]->decrement(numberLeft)) {
            delete addedCuts_[i];
            addedCuts_[i] = nullptr;
          }
        }
      }
      unlockThread();
    }
    return 1;
  }
}
/* Makes all handlers same.  If makeDefault 1 then makes top level
   default and rest point to that.  If 2 then each is copy
*/
void CbcModel::synchronizeHandlers(int /*makeDefault*/)
{
  bool defaultHandler = defaultHandler_;
  if (!defaultHandler_) {
    // Must have clone
    handler_ = handler_->clone(); // Not sure - worst is small memory leak
    defaultHandler_ = true;
  }
  if (!defaultHandler) {
    OsiClpSolverInterface *solver;
    solver = dynamic_cast< OsiClpSolverInterface * >(solver_);
    if (solver) {
      solver->passInMessageHandler(handler_);
      solver->getModelPtr()->passInMessageHandler(handler_);
    }
    solver = dynamic_cast< OsiClpSolverInterface * >(continuousSolver_);
    if (solver) {
      solver->passInMessageHandler(handler_);
      solver->getModelPtr()->passInMessageHandler(handler_);
    }
  }
}
/*
  Perform reduced cost fixing on integer variables.

  The variables in question are already nonbasic at bound. We're just nailing
  down the current situation.
*/
int CbcModel::reducedCostFix()

{
  if (!solverCharacteristics_->reducedCostsAccurate())
    return 0; // NLP
  double cutoff = getCutoff();
  double direction = solver_->getObjSenseInCbc();
  double gap = cutoff - solver_->getObjValue() * direction;
  if (gap > 1.0e10)
    return 0; // no solution yet
  double tolerance;
  solver_->getDblParam(OsiDualTolerance, tolerance);
  if (gap <= 0.0)
    gap = tolerance; // return 0;
  gap += 100.0 * tolerance;
  double integerTolerance = getDblParam(CbcIntegerTolerance);

  const double *lower = solver_->getColLower();
  const double *upper = solver_->getColUpper();
  const double *solution = solver_->getColSolution();
  const double *reducedCost = solver_->getReducedCost();
  int numberFixed = 0;
  int numberTightened = 0;

  // Debugger validation: as with CbcBoundPropagation's checkFixing(), only
  // check on the optimal path -- a NULL debugger at a B&B node whose
  // branching has already excluded the reference solution is expected and
  // must NOT be flagged (see the matching comment in
  // CbcBoundPropagation::run()). This is a plain diagnostic printf, not
  // gated behind CHECK_KNOWN_SOLUTION, so it fires in both --opt and --debug
  // builds -- reduced-cost fixing here changes column bounds directly
  // (never goes through applyRowCuts()/invalidCut()), so nothing else in the
  // row-cut-debugger infrastructure otherwise checks it. Only if
  // specialOptions_ bit 1 says the debugger's solution belongs to this
  // model's problem (it doesn't in a heuristic's sub-model, see
  // branchAndBound()).
  const OsiRowCutDebugger *rcFixDebugger = (specialOptions_ & 1) != 0
    ? solver_->getRowCutDebuggerAlways()
    : nullptr;
  const double *rcFixOptSol = nullptr;
  if (rcFixDebugger) {
    // getRowCutDebugger() would silently return NULL whenever
    // onOptimalPath() is false, which has been observed to be unreliable
    // (it only checks integer columns with a loose 1e-3 tolerance, and has
    // been seen to return false unconditionally for the *preprocessed* root
    // solver). Use getRowCutDebuggerAlways() instead and compute our own
    // manual on-path check across ALL columns (1e-6 tolerance), matching
    // the approach used for the cut-validity checks above/below.
    const double *rcRefSol = rcFixDebugger->optimalSolution();
    const double *rcLower = solver_->getColLower();
    const double *rcUpper = solver_->getColUpper();
    bool rcOnPath = true;
    for (int k = 0; k < solver_->getNumCols(); k++) {
      if (rcRefSol[k] < rcLower[k] - 1.0e-6 || rcRefSol[k] > rcUpper[k] + 1.0e-6) {
        rcOnPath = false;
        break;
      }
    }
    if (rcOnPath)
      rcFixOptSol = rcRefSol;
  }

  OsiClpSolverInterface *clpSolver = dynamic_cast< OsiClpSolverInterface * >(solver_);
  ClpSimplex *clpSimplex = nullptr;
  if (clpSolver)
    clpSimplex = clpSolver->getModelPtr();
  if (clpSimplex && (clpSimplex->status() == 3 || clpSimplex->secondaryStatus() == 9 || clpSimplex->secondaryStatus() == 10)) {
    // The LP was stopped on iterations/time (e.g. Cbc's remaining wall-clock
    // budget expired mid-resolve, see resolve()'s propagation of
    // CbcMaximumSeconds into Clp).  When that happens inside
    // ClpSimplexDual's singular-basis recovery retries, Clp restores the
    // last known good primal solution/basis status but does not get a
    // chance to recompute matching duals/reduced costs (computeDuals() is
    // skipped once problemStatus_ is left at 3), so getReducedCost() can
    // return values that are inconsistent with the just-restored column
    // statuses.  Fixing/tightening bounds from such stale reduced costs is
    // unsafe (and trips the status-consistency checks below), so just
    // skip reduced cost fixing for this incomplete solve. Besides checking
    // status() == 3 directly, also check secondaryStatus() == 9/10
    // ("status was 3 and stopped on time"/"...stopped as primal feasible",
    // see ClpModel::onStopped()): problemStatus_ can get normalized back to
    // 0 elsewhere while secondaryStatus_ still carries this residual
    // marker, so relying on status() == 3 alone is not sufficient to catch
    // every stale case (observed in practice: a reducedCostFix() SIGABRT
    // with status()==0 but secondaryStatus()==9).
    return 0;
  }
  for (int i = 0; i < numberIntegers_; i++) {
    int iColumn = integerVariable_[i];
    double djValue = direction * reducedCost[iColumn];
    double boundGap = upper[iColumn] - lower[iColumn];
    if (boundGap > integerTolerance) {
      if (solution[iColumn] < lower[iColumn] + integerTolerance && djValue * boundGap > gap) {
        // may just have been fixed before
        if (clpSimplex) {
          if (clpSimplex->getColumnStatus(iColumn) == ClpSimplex::basic) {
#ifdef COIN_DEVELOP
            printf("DJfix %d has status of %d, dj of %g gap %g, bounds %g %g\n",
              iColumn, clpSimplex->getColumnStatus(iColumn), djValue, gap,
              lower[iColumn], upper[iColumn]);
#endif
          } else if (clpSimplex->getColumnStatus(iColumn) != ClpSimplex::atLowerBound && clpSimplex->getColumnStatus(iColumn) != ClpSimplex::isFixed) {
            // Column status is inconsistent with the reduced cost sign we
            // just used to decide this fix (see the guard above this loop
            // for the known status()==3/secondaryStatus()==9/10 stale-solve
            // case). Rather than assert-crashing on what may be a similarly
            // stale but as-yet-unrecognized situation, conservatively skip
            // fixing this variable: an unnecessary skip merely costs some
            // pruning strength, while fixing off inconsistent data risks
            // cutting off the optimal solution.
            continue;
          }
        }
        double newBound = lower[iColumn];
        if (boundGap > 1.99) {
          boundGap = gap / djValue + 1.0e-4 * boundGap;
          newBound = lower[iColumn] + floor(boundGap);
          numberTightened++;
          // if (newBound)
          // printf("tighter - gap %g dj %g newBound %g\n",
          //   gap,djValue,newBound);
        }
        if (rcFixOptSol) {
          const double sv = rcFixOptSol[iColumn];
          const double tol = solver_->isInteger(iColumn) ? 0.5 : 1.0e-8;
          if (newBound < sv - tol) {
            printf("reducedCostFix BAD FIXING: col %d (%s) new upper=%g but "
                   "reference solution has %g (lower=%g, dj=%g, gap=%g)\n",
              iColumn, solver_->getColName(iColumn).c_str(), newBound, sv,
              lower[iColumn], djValue, gap);
            fflush(stdout);
          }
        }
        solver_->setColUpper(iColumn, newBound);
        numberFixed++;
      } else if (solution[iColumn] > upper[iColumn] - integerTolerance && -djValue > boundGap * gap) {
        // may just have been fixed before
        if (clpSimplex) {
          if (clpSimplex->getColumnStatus(iColumn) == ClpSimplex::basic) {
#ifdef COIN_DEVELOP
            printf("DJfix %d has status of %d, dj of %g gap %g, bounds %g %g\n",
              iColumn, clpSimplex->getColumnStatus(iColumn), djValue, gap,
              lower[iColumn], upper[iColumn]);
#endif
          } else if (clpSimplex->getColumnStatus(iColumn) != ClpSimplex::atUpperBound && clpSimplex->getColumnStatus(iColumn) != ClpSimplex::isFixed) {
            // See the matching comment in the lower-bound branch above:
            // skip rather than assert-crash on inconsistent status/dj data.
            continue;
          }
        }
        double newBound = upper[iColumn];
        if (boundGap > 1.99) {
          boundGap = -gap / djValue + 1.0e-4 * boundGap;
          newBound = upper[iColumn] - floor(boundGap);
          // if (newBound)
          // printf("tighter - gap %g dj %g newBound %g\n",
          //   gap,djValue,newBound);
          numberTightened++;
        }
        if (rcFixOptSol) {
          const double sv = rcFixOptSol[iColumn];
          const double tol = solver_->isInteger(iColumn) ? 0.5 : 1.0e-8;
          if (newBound > sv + tol) {
            printf("reducedCostFix BAD FIXING: col %d (%s) new lower=%g but "
                   "reference solution has %g (upper=%g, dj=%g, gap=%g)\n",
              iColumn, solver_->getColName(iColumn).c_str(), newBound, sv,
              upper[iColumn], djValue, gap);
            fflush(stdout);
          }
        }
        solver_->setColLower(iColumn, newBound);
        numberFixed++;
      }
    }
  }
  numberDJFixed_ += numberFixed - numberTightened;
#ifdef SWITCH_VARIABLES
  if (numberFixed)
    fixAssociated(nullptr, 0);
#endif
  return numberFixed;
}
// Collect coding to replace whichGenerator
void CbcModel::resizeWhichGenerator(int numberNow, int numberAfter)
{
  if (numberAfter > maximumWhich_) {
#define MAXIMUM_WHICH_INCREMENT 100
#define MAXIMUM_WHICH_MULTIPLIER 2
    // printf("maximumWhich from %d to %d (%d needed)\n",maximumWhich_,
    //   std::max(maximumWhich_ * MAXIMUM_WHICH_MULTIPLIER +
    //   MAXIMUM_WHICH_INCREMENT, numberAfter), numberAfter);
    maximumWhich_ = std::max(maximumWhich_ * MAXIMUM_WHICH_MULTIPLIER + MAXIMUM_WHICH_INCREMENT,
      numberAfter);
    // maximumWhich_ = numberAfter ;
    int *temp = new int[2 * maximumWhich_];
    memcpy(temp, whichGenerator_, numberNow * sizeof(int));
    delete[] whichGenerator_;
    whichGenerator_ = temp;
    memset(whichGenerator_ + numberNow, 0,
      (maximumWhich_ - numberNow) * sizeof(int));
  }
}

/** Solve the model using cuts

  This version takes off redundant cuts from node.
  Returns true if feasible.

  \todo
  Why do I need to resolve the problem? What has been done between the last
  relaxation and calling solveWithCuts?

  If numberTries == 0 then user did not want any cuts.
*/

bool CbcModel::solveWithCuts(OsiCuts &cuts, int numberTries, CbcNode *node)
/*
  Parameters:
    numberTries: (i) the maximum number of iterations for this round of cut
                     generation; if negative then we don't mind if drop is tiny.

    cuts:	(o) all cuts generated in this round of cut generation

    node: (i)     So we can update dynamic pseudo costs
*/

{
#define START_FATHOM 6
  // Limit cut passes in the tree by depth (stopCutsDepth_, default 0: no limit).
  // Not if some branching objects come from another solver (e.g.,
  // Couenne's spatial branching): it relies on cuts deep in the tree.
  if ((specialOptions_ & 2048) == 0 && stopCutsDepth_ > 0 && !hasNonCbcObjects_) {
    if (node && numberTries > 1) {
      // in main model
      if (currentDepth_ == 0) {
      } else if (currentDepth_ < stopCutsDepth_) {
        numberTries = 1; // std::min(numberTries,4);
        //} else if ((currentDepth_%2)==0) {
        // numberTries = 1;
      } else {
        numberTries = 0;
      }
    }
  }
#define CUT_HISTORY 7
  double cut_obj[CUT_HISTORY];
  for (int j = 0; j < CUT_HISTORY; j++)
    cut_obj[j] = -COIN_DBL_MAX;
  // if lazy constraints were added before normal cuts done - delete them
  OsiClpSolverInterface *clpSolver = dynamic_cast< OsiClpSolverInterface * >(solver_);
  int saveClpOptions = 0;
  if (clpSolver)
    saveClpOptions = clpSolver->specialOptions();
  // solver_->writeMps("saved");
#ifdef CBC_THREAD
  /*
      Thread mode makes a difference here only when it specifies using separate
      threads to generate cuts at the root (bit 2^1 set in threadMode_). In
     which case we'll create an array of empty CbcModels (!). Solvers will be
     cloned later.

      Don't start up threads here if we're already threaded.
    */
  CbcBaseModel *master = nullptr;
  if (numberThreads_ && (threadMode_ & 2) != 0 && !numberNodes_) {
    master = new CbcBaseModel(*this, -1);
  }
#endif
  bool feasible = true;
  int violated = 0;
  int numberRowsAtStart = solver_->getNumRows();
  // printf("solver had %d rows\n",numberRowsAtStart);
  int numberColumns = solver_->getNumCols();
  CoinBigIndex numberElementsAtStart = solver_->getNumElements();

  numberOldActiveCuts_ = numberRowsAtStart - numberRowsAtContinuous_;
#ifndef NDEBUG
  {
    int n = 0;
    for (int i = 0; i < currentNumberCuts_; i++) {
      if (addedCuts_[i])
        n++;
    }
    assert(n == numberOldActiveCuts_);
  }
#endif
  numberNewCuts_ = cuts.sizeRowCuts();
  int lastNumberCuts = numberNewCuts_;
  if (numberNewCuts_) {
    // from multiple root passes
    const OsiRowCut **addCuts = new const OsiRowCut *[numberNewCuts_];
    for (int i = 0; i < numberNewCuts_; i++) {
      addCuts[i] = cuts.rowCutPtr(i);
    }
    solver_->applyRowCuts(numberNewCuts_, addCuts);
    delete[] addCuts;
  }

  bool onOptimalPath = false;
#ifdef CHECK_KNOWN_SOLUTION
  const OsiRowCutDebugger *debugger = nullptr;
  if ((specialOptions_ & 1) != 0) {
    /*
          See OsiRowCutDebugger for details. In a nutshell, make sure that
       current variable values do not conflict with a known optimal solution.
       (Obviously this can be fooled when there are multiple solutions.)
        */
    debugger = solver_->getRowCutDebugger();
    if (debugger)
      onOptimalPath = (debugger->onOptimalPath(*solver_));
  }
#endif
  /*
      As the final action in each round of cut generation (the numberTries
     loop), we'll call takeOffCuts to remove slack cuts. These are saved into
     slackCuts and rechecked immediately after the cut generation phase of the
     loop.
    */
  OsiCuts slackCuts;
  /*
    lh:
      Resolve the problem

    The resolve will also refresh cached copies of the solver solution
    (cbcColLower_, ...) held by CbcModel.
    This resolve looks like the best point to capture a warm start for use in
    the case where cut generation proves ineffective and we need to back out
    a few tight cuts.
    I've always maintained that this resolve is unnecessary. Let's put in a hook
    to report if it's every nontrivial. -lh

    Resolve the problem. If we've lost feasibility, might as well bail out right
      after the debug stuff. The resolve will also refresh cached copies of the
      solver solution (cbcColLower_, ...) held by CbcModel.
    */
  double objectiveValue = solver_->getObjValue() * solver_->getObjSenseInCbc();
  if (node) {
    objectiveValue = node->objectiveValue();
  }
  int save = moreSpecialOptions_;
  if ((moreSpecialOptions_ & 4194304) != 0)
    moreSpecialOptions_ |= 8388608;
  int returnCode = resolve(node ? node->nodeInfo() : nullptr, 1);
  moreSpecialOptions_ = save;
#ifdef CONFLICT_CUTS
  // if infeasible conflict analysis
  if (solver_->isProvenPrimalInfeasible() && !parentModel_ && (moreSpecialOptions_ & 4194304) != 0 && clpSolver) {
    if (!topOfTree_ && masterThread_)
      topOfTree_ = masterThread_->master_->baseModel_->topOfTree_;
    int iType = 0;
    OsiRowCut *cut;
    if (topOfTree_)
      cut = clpSolver->modelCut(topOfTree_->lower(), topOfTree_->upper(),
        numberRowsAtContinuous_, whichGenerator_, iType);
    else
      cut = clpSolver->modelCut(solver_->getColLower(), solver_->getColUpper(),
        numberRowsAtContinuous_, whichGenerator_, iType);
    if (cut) {
      // cut->print();
      if (!iType) {
        int badCut = makeGlobalCut(cut);
        if (!badCut) {
#if PRINT_CONFLICT == 1
          numberConflictCuts++;
          lengthConflictCuts += cut->row().getNumElements();
#endif
#if PRINT_CONFLICT < 2
          if (handler_->logLevel() > 1) {
#endif
            printf("Conflict cut at depth %d (%d elements)\n", currentDepth_,
              cut->row().getNumElements());
            if (cut->row().getNumElements() < 3)
              cut->print();
#if PRINT_CONFLICT < 2
          }
#endif
        }
#ifdef CHECK_KNOWN_SOLUTION
        if ((specialOptions_ & 1) != 0) {
          debugger = continuousSolver_->getRowCutDebugger();
          if (debugger) {
            if (debugger->invalidCut(*cut)) {
              continuousSolver_->applyRowCuts(1, cut);
              continuousSolver_->writeMps("bad");
            }
            CoinAssert(!debugger->invalidCut(*cut));
          }
        }
#endif
      } else {
        makePartialCut(cut);
      }
      delete cut;
    }
  }
  if ((moreSpecialOptions_ & 4194304) != 0 && solver_->isProvenPrimalInfeasible() && clpSolver && clpSolver->lastAlgorithm() == 2 && clpSolver->getModelPtr()->infeasibilityRay() && !parentModel_) {
    printf("ray exists\n");
  }
#endif
  double lastObjective = solver_->getObjValue() * solver_->getObjSenseInCbc();
  cut_obj[CUT_HISTORY - 1] = lastObjective;
  // double firstObjective = lastObjective+1.0e-8+1.0e-12*fabs(lastObjective);
  /*
      Contemplate the result of the resolve.
        - CbcModel::resolve() has a hook that calls CbcStrategy::status to look
          over the solution. The net result is that resolve can return
          0 (infeasible), 1 (feasible), or -1 (feasible, but do no further
     work).
        - CbcFeasbililityBase::feasible() can return 0 (no comment),
          1 (pretend this is an integer solution), or -1 (pretend this is
          infeasible). As of 080104, this seems to be a stub to allow overrides,
          with a default implementation that always returns 0.

      Setting numberTries = 0 for `do no more work' is problematic. The main cut
      generation loop will still execute once, so we do not observe the `no
      further work' semantics.

      As best I can see, allBranchesGone is a null function as of 071220.
    */
  if (node && node->nodeInfo() && !node->nodeInfo()->numberBranchesLeft())
    node->nodeInfo()->allBranchesGone(); // can clean up
  feasible = returnCode != 0;
  if (returnCode < 0)
    numberTries = 0;
  if (problemFeasibility_->feasible(this, 0) < 0) {
    feasible = false; // pretend infeasible
  }
#ifdef CHECK_KNOWN_SOLUTION
  if (onOptimalPath && (solver_->isDualObjectiveLimitReached() || !feasible)) {
    printf("help 1\n");
  }
#endif
#ifdef MORE_DJ_FIXING
  if (feasible) {
    reducedCostFix();
  }
#endif
  /*
      NEW_UPDATE_OBJECT is defined to 0 when unthreaded (CBC_THREAD undefined),
     2 when threaded. No sign of 1 as of 071220.

      At present, there are two sets of hierarchies for branching classes. Call
      them CbcHier and OsiHier. For example, we have OsiBranchingObject, with
      children CbcBranchingObject and OsiTwoWayBranchingObject. All
      specialisations descend from one of these two children. Similarly, there
     is OsiObject, with children CbcObject and OsiObject2.

      In the original setup, there's a single CbcBranchDecision object attached
      to CbcModel (branchingMethod_). It has a field to hold the current CbcHier
      branching object, and the updateInformation routine reaches through the
      branching object to update the underlying CbcHier object.

      NEW_UPDATE_OBJECT = 0 would seem to assume the original setup. But,
      if we're using the OSI hierarchy for objects and branching, a call to a
      nontrivial branchingMethod_->updateInformation would have no effect (it
      would expect a CbcObject to work on) or perhaps crash.  For the
      default CbcBranchDefaultDecision, updateInformation is a noop (actually
      defined in the base CbcBranchDecision class).

      NEW_UPDATE_OBJECT = 2 looks like it's prepared to cope with either CbcHier
     or OsiHier, but it'll be executed only when threads are activated. See the
      comments below. The setup is scary.

      But ... if the OsiHier update actually reaches right through to the object
      list in the solver, it should work just fine in unthreaded mode. It would
      seem that the appropriate thing to do in unthreaded mode would be to
     choose between the existing code for NEW_UPDATE_OBJECT = 0 and the OsiHier
     code for NEW_UPDATE_OBJECT = 2. But I'm going to let John hash that out.
     The worst that can happen is inefficiency because I'm not properly updating
     an object.
    */

  // Update branching information if wanted
  if (node && branchingMethod_) {
    OsiBranchingObject *bobj = node->modifiableBranchingObject();
    CbcBranchingObject *cbcobj = dynamic_cast< CbcBranchingObject * >(bobj);
    if (cbcobj && cbcobj->object()) {
      CbcObject *object = cbcobj->object();
      CbcObjectUpdateData update = object->createUpdateInformation(solver_, node, cbcobj);
      // have to compute object number as not saved
      CbcSimpleInteger *simpleObject = static_cast< CbcSimpleInteger * >(object);
      int iObject = simpleObject->position();
#ifndef NDEBUG
      int iColumn = simpleObject->columnNumber();
      int jObject;
      for (jObject = 0; jObject < numberObjects_; jObject++) {
        simpleObject = static_cast< CbcSimpleInteger * >(object_[jObject]);
        if (simpleObject->columnNumber() == iColumn)
          break;
      }
      assert(jObject < numberObjects_ && iObject == jObject);
#else
#ifdef CBCMODEL_TIGHTEN_BOUNDS
      int iColumn = simpleObject->columnNumber();
#endif
#endif
      update.objectNumber_ = iObject;
      // Care! We must be careful not to update the same variable in parallel
      // threads.
      addUpdateInformation(update);
      // update here using THIS model's own object (not the potentially shared
      // update.object_ which may belong to the base model or another thread's model)
      {
        CbcObject *object = dynamic_cast< CbcObject * >(object_[update.objectNumber_]);
        if (object)
          object->updateInformation(update);
      }
      // #define CBCMODEL_TIGHTEN_BOUNDS
#ifdef CBCMODEL_TIGHTEN_BOUNDS
      double cutoff = getCutoff();
      if (feasible && cutoff < 1.0e20) {
        int way = cbcobj->way();
        // way is what will be taken next
        way = -way;
        double value = cbcobj->value();
        // const double * lower = solver_->getColLower();
        // const double * upper = solver_->getColUpper();
        double objectiveChange = lastObjective - objectiveValue;
        if (objectiveChange > 1.0e-5) {
          CbcIntegerBranchingObject *branch = dynamic_cast< CbcIntegerBranchingObject * >(cbcobj);
          assert(branch);
          if (way < 0) {
            double down = value - floor(value);
            double changePer = objectiveChange / (down + 1.0e-7);
            double distance = (cutoff - objectiveValue) / changePer;
            distance += 1.0e-3;
            if (distance < 5.0) {
              double newLower = ceil(value - distance);
              const double *downBounds = branch->downBounds();
              if (newLower > downBounds[0]) {
                // printf("%d way %d bounds %g %g value %g\n",
                //     iColumn,way,lower[iColumn],upper[iColumn],value);
                // printf("B Could increase lower bound on %d from %g to %g\n",
                //     iColumn,downBounds[0],newLower);
                solver_->setColLower(iColumn, newLower);
              }
            }
          } else {
            double up = ceil(value) - value;
            double changePer = objectiveChange / (up + 1.0e-7);
            double distance = (cutoff - objectiveValue) / changePer;
            distance += 1.0e-3;
            if (distance < 5.0) {
              double newUpper = floor(value + distance);
              const double *upBounds = branch->upBounds();
              if (newUpper < upBounds[1]) {
                // printf("%d way %d bounds %g %g value %g\n",
                //     iColumn,way,lower[iColumn],upper[iColumn],value);
                // printf("B Could decrease upper bound on %d from %g to %g\n",
                //     iColumn,upBounds[1],newUpper);
                solver_->setColUpper(iColumn, newUpper);
              }
            }
          }
        }
      }
#endif
    } else {
      OsiIntegerBranchingObject *obj = dynamic_cast< OsiIntegerBranchingObject * >(bobj);
      if (obj) {
        const OsiObject *object = obj->originalObject();
        // have to compute object number as not saved
        int iObject;
        int iColumn = object->columnNumber();
        for (iObject = 0; iObject < numberObjects_; iObject++) {
          if (object_[iObject]->columnNumber() == iColumn)
            break;
        }
        assert(iObject < numberObjects_);
        int branch = obj->firstBranch();
        if (obj->branchIndex() == 2)
          branch = 1 - branch;
        assert(branch == 0 || branch == 1);
        double originalValue = node->objectiveValue();
        double objectiveValue = solver_->getObjValue() * solver_->getObjSenseInCbc();
        double changeInObjective = std::max(0.0, objectiveValue - originalValue);
        double value = obj->value();
        double movement;
        if (branch)
          movement = ceil(value) - value;
        else
          movement = value - floor(value);
        branchingMethod_->chooseMethod()->updateInformation(
          iObject, branch, changeInObjective, movement,
          0 /*(feasible) ? 0 : 1; */);
      }
    }
  }

#ifdef CBC_DEBUG
  if (feasible) {
    printf("Obj value %g (%s) %d rows\n", solver_->getObjValue(),
      (solver_->isProvenOptimal()) ? "proven" : "unproven",
      solver_->getNumRows());
  }

  else {
    printf("Infeasible %d rows\n", solver_->getNumRows());
  }
#endif
#ifdef CHECK_KNOWN_SOLUTION
  if ((specialOptions_ & 1) != 0) {
    /*
          If the RowCutDebugger said we were compatible with the optimal
       solution, and now we're suddenly infeasible, we might be confused. Then
       again, we may have fathomed by bound, heading for a rediscovery of an
       optimal solution.
        */
    if (onOptimalPath && !solver_->isDualObjectiveLimitReached()) {
      if (!feasible) {
        solver_->writeMpsNative("infeas.mps", nullptr, nullptr, 2);
        solver_->getRowCutDebuggerAlways()->printOptimalSolution(*solver_);
        CoinWarmStartBasis *slack = dynamic_cast< CoinWarmStartBasis * >(solver_->getEmptyWarmStart());
        solver_->setWarmStart(slack);
        delete slack;
        solver_->setHintParam(OsiDoReducePrint, false, OsiHintDo, 0);
        solver_->initialSolve();
      }
      assert(feasible);
    }
  }
#endif

  if (!feasible) {
    numberInfeasibleNodes_++;
    if (clpSolver)
      clpSolver->setSpecialOptions(saveClpOptions);
    return (false);
  }
  double change = lastObjective - objectiveValue;
  if (change > 1.0e-10) {
    dblParam_[CbcSmallestChange] = std::min(dblParam_[CbcSmallestChange], change);
    dblParam_[CbcSumChange] += change;
    dblParam_[CbcLargestChange] = std::max(dblParam_[CbcLargestChange], change);
    intParam_[CbcNumberBranches]++;
  }
  sumChangeObjective1_ += solver_->getObjValue() * solver_->getObjSenseInCbc() - objectiveValue;
  if (maximumSecondsReached() || eventHappened_)
    numberTries = 0; // exit
  if ((moreSpecialOptions2_ & (2048 | 4096)) != 0 && currentDepth_ > 5) {
    // howOftenGlobalScan_ = 10;
    int type = (moreSpecialOptions2_ & (2048 | 4096)) >> 11;
    if (type == 1) {
      int n = 0;
      int k = currentDepth_;
      while (k) {
        if ((k & 1) != 0)
          n++;
        k = k >> 1;
      }
      if (n > 1)
        numberTries = 0;
    } else if (type == 2) {
      if ((currentDepth_ % 4) != 0)
        numberTries = 0;
    } else {
      if ((currentDepth_ % 8) != 0)
        numberTries = 0;
    }
  }
  // if ((numberNodes_%100)==0)
  // printf("XXa sum obj changed by %g\n",sumChangeObjective1_);
  /*
    Do reduced cost fixing.
  */
  reducedCostFix();
#ifdef CBC_PROBE_10
  if (depth10Probing_ && (currentDepth_ == 10 || (CBC_PROBE_10 > 2 && currentDepth_ > 0)) && (specialOptions_ & 2048) == 0) {
    // do a quick probe - just for column cuts
    // could also do before fathommany (i.e. from cbcnode)
    OsiCuts cs;
    CglTreeInfo info;
    info.level = 10;
    info.pass = 0;
    info.formulation_rows = solver_->getNumRows();
    info.inTree = true;
    // miss out some things
    info.options = 16384;
    // if works specialize
    depth10 *info10 = reinterpret_cast< depth10 * >(depth10Probing_);
    int ninfeas = info10->probe10Depth->generateCutsAndModify(*solver_, cs, &info);
    // int ninfeas = probe10Depth->generateCuts7(*solver_,cs,&info);
    info10->number10Depth++;
    if (ninfeas) {
      // infeasible
      info10->numberInf10Depth++;
      info10->numberGoodProbe10Depth += 2;
      return false;
    }
    int nCuts = cs.sizeColCuts();
    if (!nCuts) {
      if (info10->number10Depth > info10->lastGoodProbe10Depth + 10 && info10->numberGoodProbe10Depth * 10 < info10->number10Depth) {
        // give up
#ifdef CBC_MORE_PRINTING
        printf("Giving up after %d 10Depth probes %d success %d bounds changed in %d cuts (%d times infeasible)\n",
          info10->number10Depth, info10->numberGoodProbe10Depth,
          info10->number10ChangedTotal, info10->number10DepthChanged,
          info10->numberInf10Depth);
#endif
        delete info10->probe10Depth;
        delete info10;
        depth10Probing_ = nullptr;
      }
    } else {
      // printf("XYZ after %d 10Depth probes %d success %d bounds changed in %d cuts (%d times infeasible)\n",
      //        number10Depth,numberGoodProbe10Depth,number10ChangedTotal,number10DepthChanged,numberInf10Depth);
      //  some cuts
      //  how do we see if infeasible
      info10->lastGoodProbe10Depth = info10->number10Depth;
      info10->numberGoodProbe10Depth++;
      int n = 0;
      const double *lower = solver_->getColLower();
      const double *upper = solver_->getColUpper();
      const double *solution = solver_->getColSolution();
      int numberColumns = solver_->getNumCols();
      const double *newLower = info10->probe10Depth->colLower();
      const double *newUpper = info10->probe10Depth->colUpper();
      // may want resolve even if still feasible??
      bool resolveNeeded = false;
      for (int i = 0; i < numberColumns; i++) {
        double lo = newLower[i];
        if (lo > lower[i]) {
          // printf("A %d lower %g to %g\n",i,lower[i],lo);
          n++;
#if CBC_PROBE_10 > 1
          if (solver_->isInteger(i)) {
            lo = ceil(lo - 1.0e-5);
            solver_->setColLower(i, lo);
            if (lo > solution[i])
              resolveNeeded = true;
          } else if (lo <= solution[i]) {
            solver_->setColLower(i, lo);
          }
#endif
        }
        double up = newUpper[i];
        if (up < upper[i]) {
          // printf("A %d upper %g to %g\n",i,upper[i],up);
          n++;
#if CBC_PROBE_10 > 1
          if (solver_->isInteger(i)) {
            up = floor(up + 1.0e-5);
            solver_->setColUpper(i, up);
            if (up < solution[i])
              resolveNeeded = true;
          } else if (up >= solution[i]) {
            solver_->setColUpper(i, up);
          }
#endif
        }
      }
      info10->number10DepthChanged += n;
      info10->number10ChangedTotal += n;
#if CBC_PROBE_10 > 1
      if (resolveNeeded) {
        // printf("Resolve needed\n");
        solver_->resolve();
      }
#endif
    }
  }
#endif
  objectiveValue = solver_->getObjValue() * solver_->getObjSenseInCbc();
  // Return at once if numberTries zero
  if (!numberTries) {
    cuts = OsiCuts();
    numberNewCuts_ = 0;
    if (clpSolver)
      clpSolver->setSpecialOptions(saveClpOptions);
    setPointers(solver_);
    return true;
  }
  /*
      Set up for at most numberTries rounds of cut generation. If numberTries is
      negative, we'll ignore the minimumDrop_ cutoff and keep generating cuts
     for the specified number of rounds.
    */
  double minimumDrop = minimumDrop_;
  bool allowZeroIterations = false;
  int maximumBadPasses = 0;
  int consecutiveRootDropMisses = 0;
  if (numberTries < 0) {
    numberTries = -numberTries;
    // minimumDrop *= 1.0e-5 ;
    // if (numberTries >= -1000000) {
    // numberTries=100;
    minimumDrop = -1.0;
    // }
    // numberTries=std::max(numberTries,100);
    allowZeroIterations = true;
  }
  int saveNumberTries = numberTries;
  const bool rootDropPatience = !node && !parentModel_ && !numberNodes_
    && !allowZeroIterations && minimumDrop > 0.0 && rootCutDropPatience_ > 1;
  /*
      Is it time to scan the cuts in order to remove redundant cuts? If so, set
      up to do it.
    */
  int fullScan = 0;
  if ((numberNodes_ % SCANCUTS) == 0 || (specialOptions_ & 256) != 0) {
    fullScan = 1;
    if (!numberNodes_ || (specialOptions_ & 256) != 0)
      fullScan = 2;
    specialOptions_ &= ~256; // mark as full scan done
  }

  double direction = solver_->getObjSenseInCbc();
  double startObjective = solver_->getObjValue() * direction;
  // At the root, the objective of the last LP solved to optimality: a valid
  // bound if the time limit stops a later resolve.
  double lastSolvedObjective = solver_->isProvenOptimal() ? startObjective : -COIN_DBL_MAX;

  currentPassNumber_ = 0;
  // Really primalIntegerTolerance; relates to an illposed problem with various
  // integer solutions depending on integer tolerance.
  // double primalTolerance = 1.0e-7 ;
  // We may need to keep going on
  bool keepGoing = false;
  // Say we have not tried one last time
  int numberLastAttempts = 0;
  /* Get experimental option as to when to stop adding cuts
       0 - old style
       1 - new style
       2 - new style plus don't break if zero cuts first time
       3 - as 2 but last drop has to be >0.1*min to say OK
    */
  int experimentBreak = (moreSpecialOptions_ >> 11) & 3;
  // Whether to increase minimum drop
  bool increaseDrop = (moreSpecialOptions_ & 8192) != 0;
  for (int i = 0; i < numberCutGenerators_; i++)
    generator_[i]->setWhetherInMustCallAgainMode(false);
  // Announce the start of root-node cut generation.
  if (!node) {
    // If the time limit has already been reached (e.g. FPump consumed all the
    // budget), skip cut generation entirely rather than hanging in an
    // expensive CglProbing pass that has no internal time limit.
    if (maximumSecondsReached() || eventHappened_) {
      numberTries = 0;
    } else {
      handler_->message(CBC_ROOT_START, messages_) << CoinMessageEol;
    }
  }
  /*
      Begin cut generation loop. Cuts generated during each iteration are
      collected in theseCuts. The loop can be divided into four phases:
       1) Prep: Fix variables using reduced cost. In the first iteration only,
          consider scanning globalCuts_ and activating any applicable cuts.
       2) Cut Generation: Call each generator and heuristic registered in the
          generator_ and heuristic_ arrays. Newly generated global cuts are
          copied to globalCuts_ at this time.
       3) Cut Installation and Reoptimisation: Install column and row cuts in
          the solver. Copy row cuts to cuts (parameter). Reoptimise.
       4) Cut Purging: takeOffCuts() removes inactive cuts from the solver, and
          does the necessary bookkeeping in the model.
    */
  do {
    currentPassNumber_++;
    numberTries--;
    if (!node && !parentModel_ && solver_->isProvenOptimal())
      reportDualBound(solver_->getObjValue() * solver_->getObjSenseInCbc(),
        currentPassNumber_ == 1 ? "rootLP" : "cutpass");
#ifdef CBC_DUMP_CLQSEP_FIXTURE
    // Capture the clique-separation fixture. This is the one point where the
    // preprocessed matrix, its optimal LP solution and basis, and the conflict
    // graph CglBKClique is about to query are all simultaneously consistent:
    // the root LP has just been solved, and no cut has yet been applied. One
    // pass later the matrix has grown rows and the LP has moved.
    if (currentPassNumber_ == 1 && !node && !parentModel_)
      cbcDumpClqFixture(solver_, "sep");
#endif
#ifdef CBC_DUMP_ROOT_FIXTURE
    // Capture the whole-root-processing fixture at the same point, for the same
    // reason: this is where the preprocessed matrix and the optimal root LP
    // solution/basis are simultaneously consistent and no cut generator or root
    // heuristic has run yet. Unlike the per-generator fixtures above, this one
    // is generator-agnostic: a replay driver rebuilds a CbcModel directly around
    // it and attaches whatever cut generators / heuristics it wants to
    // experiment with, so a single fixture per instance covers every strategy.
    if (currentPassNumber_ == 1 && !node && !parentModel_)
      cbcDumpRootFixture(solver_, "root");
#endif
#ifdef CBC_DUMP_ZEROHALF_FIXTURE
    // Capture the 0-1/2 separation fixture at the same point, and for the same
    // reason: CglZeroHalf::generateCuts reads the matrix, the column bounds and
    // the LP solution, and all three are consistent here only. One pass later
    // the cuts just added have changed the matrix and moved the LP.
    if (currentPassNumber_ == 1 && !node && !parentModel_)
      cbcDumpZeroHalfFixture(solver_, "zh");
#endif
#ifdef CBC_DUMP_PROBING_FIXTURE
    // Capture the CglProbing fixture at the same point, for the same reason:
    // probe() reads the matrix, the column bounds and the LP solution (whose
    // fractionality decides the order of lookedAt_), and all three are mutually
    // consistent only here.
    //
    // Pass 1 specifically, and not merely for consistency: CbcCutGenerator sets
    // info->pass = currentPassNumber_ - 1, so this is the pass where pass == 0,
    // and probe() then sets justFix = -1 and overrides maxProbe with
    // numberThisTime_ -- every candidate column is probed. Later passes keep
    // only every 4th. So this is both the consistent point and the expensive
    // call, which is the one worth optimizing.
    //
    // The info fields are passed explicitly rather than re-derived, because they
    // are what makes a replay reproduce CBC's call: options is assigned outright
    // by CbcCutGenerator (not or-ed), so all of 64/2048/16384 are clear here,
    // and strengthenRow is NULL on this path.
    if (currentPassNumber_ == 1 && !node && !parentModel_) {
      int probeOptions = 0;
      for (int iGen = 0; iGen < numberCutGenerators_; ++iGen) {
        if (dynamic_cast< CglProbing * >(generator_[iGen]->generator())) {
          probeOptions = generator_[iGen]->globalCutsAtRoot() ? 8 : 0;
          break;
        }
      }
      cbcDumpProbingFixture(solver_, "probe", currentPassNumber_ - 1,
        probeOptions, 0, numberRowsAtContinuous_, 0, getMaximumSeconds());
    }
#endif
#ifdef CBC_DUMP_GOMORY_FIXTURE
    // Capture the CglGomory fixture at the same point, but for a stronger reason
    // than the other three: CglGomory::needsOptimalBasis() is true, and the cut is
    // a row of the simplex tableau at the basis the solver holds *right now*. One
    // pass later the cuts just added have changed the matrix, the LP has moved, and
    // the basis is a different one -- so this is not merely the consistent point,
    // it is the only point at which the algorithm's actual input exists.
    //
    // Pass 1 is also the expensive call, for two separate reasons. limitAtRoot_
    // (1000, or 2000 above 5000 columns) applies rather than limit_ (50), so cuts
    // up to twenty times longer are accepted; and info.pass == 0 sets
    // tolerance1 = 1.0, which turns the accuracy test at CglGomory.cpp:1238 into an
    // absolute 1e-7 instead of a relative one -- a different acceptance rule, so
    // later passes are not simply this call with fewer candidates.
    //
    // options is passed as an explicit 0 rather than re-derived from the generator,
    // and it is 0 for a reason worth recording at the call site: every bit
    // CbcCutGenerator.cpp:309-353 can set is clear here. Gomory's howOften is
    // translate[CGIfMove] == -98, which is not < -900, so globalCutsAtRoot() and
    // globalCuts() (bits 8 and 16) are both false; strongCuts is false on the first
    // pass because the cut_obj history is still -COIN_DBL_MAX (bit 32); fullScan is
    // 2 at the root, not negative (bit 128); nothing in Cbc/src sets
    // moreSpecialOptions() & 16384 (bit 256); there is no parentModel (bit 512);
    // and this is not must-call-again mode (bit 1024). See CbcGomoryFixtureDump.hpp
    // for what each of those turns off inside the generator -- notably doSorted,
    // whose falsity means the secondaryCuts flush never runs.
    if (currentPassNumber_ == 1 && !node && !parentModel_) {
      int gomoryLimitAtRoot = 1000;
      for (int i = 0; i < numberCutGenerators_; i++) {
        const CglGomory *gomory
          = dynamic_cast< const CglGomory * >(generator_[i]->generator());
        if (gomory) {
          gomoryLimitAtRoot = gomory->getLimitAtRoot();
          break;
        }
      }
      cbcDumpGomoryFixture(solver_, "gomory", currentPassNumber_ - 1, 0, 0,
        numberRowsAtContinuous_, getMaximumSeconds(), gomoryLimitAtRoot);
    }
#endif
#ifdef CBC_DUMP_TWOMIR_FIXTURE
    // Capture the CglTwomir fixture at the same point. Like Gomory, and unlike the
    // first three, this is not merely the consistent point but the only point at
    // which the algorithm's input exists: needsOptimalBasis() is true
    // (CglTwomir.cpp:2241-2246) and DGG_generateTabRowCuts builds its own
    // CoinFactorization from the basis the solver holds right now (:1569), then
    // BTRANs a unit vector through it once per candidate (:1044). It does not go
    // through getBInvARow at all, but it is just as much a function of this
    // specific basis -- a degenerate vertex has many, and each gives different
    // tableau rows and so different cuts.
    //
    // Pass 1 is the call worth measuring for three reasons, all different from
    // Gomory's:
    //
    //   - max_elements is getNumCols() here, not 250 and not 50000:
    //     CglTwomir.cpp:301-302 overwrites it when (!info.pass ||
    //     (info.options & 32)). It gates the emit loop at :335, so this pass keeps
    //     cuts every later pass would discard.
    //   - the tableau stage is alive only while info.level < 1 && info.pass < 6
    //     (:314). Pass 6 onward is the formulation stage alone -- a structurally
    //     different call, not a cheaper version of this one.
    //   - switches[TwoMirCuts] is 1 (CbcSolverCutSetup.cpp:383), i.e.
    //     setSwitchOffIfLessThan(1), so CbcCutGenerator disables TwoMirCuts for the
    //     whole solve if this very call returns no row cut. This is therefore the
    //     only call that always happens, and the population it defines is exactly
    //     the population the kill switch judges.
    //
    // options is passed as an explicit 0, re-derived for Twomir rather than
    // inherited from the Gomory block above: howOften is translate[CGIfMove] ==
    // -98, not < -900, so bits 8 and 16 are clear; strongCuts is false on the
    // first pass (bit 32); fullScan is 2 at the root (bit 128); nothing sets
    // moreSpecialOptions() & 16384 (bit 256); no parentModel (bit 512); not
    // must-call-again (bit 1024). Bit 32 matters more here than for Gomory --
    // it is the second half of the max_elements test just described, so a later
    // pass with strongCuts set raises the cap back up rather than lowering it.
    if (currentPassNumber_ == 1 && !node && !parentModel_) {
      cbcDumpTwomirFixture(solver_, "twomir", currentPassNumber_ - 1, 0, 0,
        numberRowsAtContinuous_, getMaximumSeconds());
    }
#endif
#ifdef CBC_DUMP_MIR_FIXTURE
    // Capture the CglMixedIntegerRounding2 fixture at the same point. The three
    // reasons this is the right point are all different from Gomory's and
    // Twomir's, and the first is a caveat rather than a justification:
    //
    //   - needsOptimalBasis() is FALSE for MIR2 -- it is not overridden, and the
    //     generator never touches getBInvARow, getBInvRow or a CoinFactorization.
    //     It reads getColSolution(), getRowActivity(), getColUpper/Lower(),
    //     getRowSense(), getRightHandSide() and getColType(). But the LP point is
    //     still the input, by a less obvious route: mixIntRoundPreprocess resolves
    //     every RANGE row into a one-sided row by comparing the row activity to the
    //     two bounds (CglMixedIntegerRounding2.cpp:508-517, ties to 'L'), and the
    //     resolved sense_/RHS_ is what determineRowType classifies. A different
    //     vertex therefore gives a different set of ROW_MIX / ROW_CONT / ROW_INT
    //     rows -- a different starting-row list, not merely different cuts.
    //   - pass 0 is the ONLY pass where the wide-cut filter at :1001-1008 is off:
    //     it rejects cuts with n > 0.8*numCols_, but only `if (info_->pass ||
    //     info_->inTree)`. So this call accepts cuts every later pass discards --
    //     the counterpart of CglGomory's limitAtRoot_, and what makes pass 0 both
    //     the widest and the most expensive call.
    //   - setDoPreproc(1) (CbcSolverCutSetup.cpp:342) means preprocessing re-runs
    //     on every call, so pass 0 is not a warm-up whose state later passes
    //     inherit; each pass is self-contained. What singles this one out is that
    //     both the MAXAGGR_ handling (:47) and the MODIFY_LP==2 deep-copy-and-
    //     recurse branch (:84-176) key off !info.inTree / info.level >= 0.
    //
    // Unlike Twomir there is no kill switch to define the population: switches for
    // MixedIntegerRounding2 is 0 | (ALL_LAGRANGEAN * lagrangeanFlag) with
    // lagrangeanFlag 0 (CbcSolverCutSetup.cpp:347), i.e. setSwitchOffIfLessThan(0),
    // which CbcCutGenerator can never satisfy. A "disabled" next-run in the
    // generator table is ordinary frequency tuning after the root.
    //
    // options is passed as an explicit 0, re-derived for MIR2: howOften is
    // translate[CGIfMove] == -98, not < -900, so bits 8 and 16 are clear;
    // strongCuts is false on the first pass (bit 32); fullScan is 2 at the root
    // (bit 128); nothing sets moreSpecialOptions() & 16384 (bit 256); no
    // parentModel (bit 512); not must-call-again (bit 1024). Bits 4 and 8 are the
    // ones that matter here: generateCuts:215-219 marks the cuts globally valid
    // exactly when !info.inTree && ((options&4) || ((options&8) && !info.pass)),
    // so with options 0 the root pass-0 cuts are NOT marked globally valid, and a
    // replay passing a nonzero options would differ in a field the comparison
    // checks.
    if (currentPassNumber_ == 1 && !node && !parentModel_) {
      cbcDumpMirFixture(solver_, "mir", currentPassNumber_ - 1, 0, 0,
        numberRowsAtContinuous_, getMaximumSeconds());
    }
#endif
    if (numberTries < 0 && keepGoing) {
      // switch off all normal generators (by the generator's opinion of normal)
      // Intended for situations where the primal problem really isn't complete,
      // and there are `not normal' cut generators that will augment.
      for (int i = 0; i < numberCutGenerators_; i++) {
        if (!generator_[i]->mustCallAgain())
          generator_[i]->setSwitchedOff(true);
        else
          generator_[i]->setWhetherInMustCallAgainMode(true);
      }
    }
    keepGoing = false;
    OsiCuts theseCuts;
    /*
          Scan previously generated global column and row cuts to see if any are
          useful.
        */
    int numberViolated = 0;
    if ((currentPassNumber_ == 1 || !numberNodes_) && howOftenGlobalScan_ > 0 && (numberNodes_ % howOftenGlobalScan_) == 0) {
      // global column cuts now done in node at top of tree
      int numberCuts = numberCutGenerators_ ? globalCuts_.sizeRowCuts() : 0;
      if (numberCuts) {
        // possibly extend whichGenerator
        resizeWhichGenerator(0, numberCuts);
        // only add new cuts up to 10% of current elements
        CoinBigIndex numberElements = solver_->getNumElements();
        int numberColumns = solver_->getNumCols();
        CoinBigIndex maximumAdd = std::max(numberElements / 10,
                                    static_cast< CoinBigIndex >(2 * numberColumns))
          + 100;
        double *violations = new double[numberCuts];
        int *which = new int[numberCuts];
        int numberPossible = 0;
        for (int i = 0; i < numberCuts; i++) {
          OsiRowCut *thisCut = globalCuts_.rowCutPtr(i);
          double violation = thisCut->violated(cbcColSolution_);
          if (thisCut->effectiveness() == COIN_DBL_MAX) {
            // see if already there
            int j;
            for (j = 0; j < currentNumberCuts_; j++) {
              if (addedCuts_[j] == thisCut)
                break;
            }
            if (j == currentNumberCuts_)
              violation = COIN_DBL_MAX;
            // else
            // printf("already done??\n");
          }
          if (violation > 0.005) {
            violations[numberPossible] = -violation;
            which[numberPossible++] = i;
          }
        }
        CoinSort_2(violations, violations + numberPossible, which);
        for (int i = 0; i < numberPossible; i++) {
          int k = which[i];
          OsiRowCut *thisCut = globalCuts_.rowCutPtr(k);
          assert(
            thisCut->violated(cbcColSolution_) > 0.005 /*primalTolerance*/ || thisCut->effectiveness() == COIN_DBL_MAX);
#ifdef CHECK_KNOWN_SOLUTION
          if ((specialOptions_ & 1) != 0 && !parentModel_) {
            CoinAssert(
              !solver_->getRowCutDebuggerAlways()->invalidCut(*thisCut));
          }
#endif
          whichGenerator_[numberViolated++] = 20099;
#ifndef GLOBAL_CUTS_JUST_POINTERS
          theseCuts.insert(*thisCut);
#else
          theseCuts.insert(thisCut);
#endif
          if (violations[i] != -COIN_DBL_MAX)
            maximumAdd -= thisCut->row().getNumElements();
          if (maximumAdd < 0)
            break;
        }
        delete[] which;
        delete[] violations;
        numberGlobalViolations_ += numberViolated;
      }
    }
    /*
          Generate new cuts (global and/or local) and/or apply heuristics.  If
          CglProbing is used, then it should be first as it can fix continuous
          variables.

          At present, CglProbing is the only case where generateCuts will return
          true. generateCuts actually modifies variable bounds in the solver
       when CglProbing indicates that it can fix a variable. Reoptimisation is
       required to take full advantage.

          The need to resolve here should only happen after a heuristic
       solution. optimalBasisIsAvailable resolves to basisIsAvailable, which
       seems to be part of the old OsiSimplex API. Doc'n says `Returns true if a
       basis is available and the problem is optimal. Should be used to see if
       the BinvARow type operations are possible and meaningful.' Which means
       any solver other the clp is probably doing a lot of unnecessary resolves
       right here. (Note default OSI implementation of optimalBasisIsAvailable
       always returns false.)
        */
    if (solverCharacteristics_->warmStart() && !solver_->optimalBasisIsAvailable()) {
      // printf("XXXXYY no opt basis\n");
      feasible = resolve(node ? node->nodeInfo() : nullptr, 3);
    }
    if (nextRowCut_) {
      // branch was a cut - add it
      theseCuts.insert(*nextRowCut_);
      if (handler_->logLevel() > 1)
        nextRowCut_->print();
      const OsiRowCut *cut = nextRowCut_;
      double lb = cut->lb();
      double ub = cut->ub();
      int n = cut->row().getNumElements();
      const int *column = cut->row().getIndices();
      const double *element = cut->row().getElements();
      double sum = 0.0;
      for (int i = 0; i < n; i++) {
        int iColumn = column[i];
        double value = element[i];
        // if (cbcColSolution_[iColumn]>1.0e-7)
        // printf("value of %d is %g\n",iColumn,cbcColSolution_[iColumn]);
        sum += value * cbcColSolution_[iColumn];
      }
      delete nextRowCut_;
      nextRowCut_ = nullptr;
      if (handler_->logLevel() > 1)
        printf("applying branch cut, sum is %g, bounds %g %g\n", sum, lb, ub);
      // possibly extend whichGenerator
      resizeWhichGenerator(numberViolated, numberViolated + 1);
      // set whichgenerator (also serves as marker to say don't delete0
      whichGenerator_[numberViolated++] = 20098;
    }

    // reset probing info
    // if (probingInfo_)
    // probingInfo_->initializeFixing();
    int i;
    // If necessary make cut generators work harder
    bool strongCuts = (!node && cut_obj[CUT_HISTORY - 1] != -COIN_DBL_MAX && fabs(cut_obj[CUT_HISTORY - 1] - cut_obj[CUT_HISTORY - 2]) < 1.0e-7 + 1.0e-6 * fabs(cut_obj[CUT_HISTORY - 1]));
    for (i = 0; i < numberCutGenerators_; i++)
      generator_[i]->setIneffectualCuts(strongCuts);
    // Print per-pass details at root (every pass).
    if (!node) {
      double now = getCurrentSeconds();
      int nFrac = 0;
      double suminf = 0.0;
      const double *solution = solver_->getColSolution();
      const double intTol = getIntegerTolerance();
      for (int i = 0; i < numberIntegers_; i++) {
        double val = solution[integerVariable_[i]];
        double frac = val - std::floor(val);
        if (frac > 0.5) frac = 1.0 - frac;
        if (frac > intTol) {
          nFrac++;
          suminf += frac;
        }
      }
      handler_->message(CBC_ROOT_DETAIL, messages_)
        << currentPassNumber_ << solver_->getNumRows()
        << solver_->getNumRows() - numberRowsAtContinuous_
        << nFrac << suminf
        << trueObjValue(solver_->getObjValue()) << now << CoinMessageEol;
    }
    // see if looks like solution
    bool lazy = false;
    if ((moreSpecialOptions2_ & 65536) != 0) {
      const double *solution = solver_->getColSolution();
      const double *lower = solver_->getColLower();
      const double *upper = solver_->getColUpper();
      double integerTolerance = getIntegerTolerance();
      int iLook;
      for (iLook = 0; iLook < numberIntegers_; iLook++) {
        int iColumn = integerVariable_[iLook];
        double value = solution[iColumn];
        value = std::max(value, lower[iColumn]);
        value = std::min(value, upper[iColumn]);
        double nearest = floor(value + 0.5);
        if (fabs(value - nearest) > integerTolerance)
          break;
      }
      if (iLook == numberIntegers_) {
        keepGoing = true; // say must go round
        lazy = true;
      }
    }
    // Is Necessary for Bonmin? Always keepGoing if cuts have been generated in
    // last iteration (taken from similar code in Cbc-2.4)
    if (solverCharacteristics_->solutionAddsCuts() && numberViolated) {
      for (i = 0; i < numberCutGenerators_; i++) {
        if (generator_[i]->mustCallAgain()) {
          keepGoing = true; // say must go round
          break;
        }
      }
    }
    if ((!keepGoing || lazy) && feasible) {
      // Status for single pass of cut generation
      int status = 0;
      /*
          threadMode with bit 2^1 set indicates we should use threads for root
         cut generation.
        */
      if ((threadMode_ & 2) == 0 || numberNodes_) {
        status = serialCuts(theseCuts, node, slackCuts, lastNumberCuts);
      } else {
        // do cuts independently
#ifdef CBC_THREAD
        status = parallelCuts(master, theseCuts, node, slackCuts, lastNumberCuts);
#endif
      }
      // Do we need feasible and violated?
      feasible = (status >= 0);
      if (status == 1)
        keepGoing = true;
      else if (status == 2)
        numberTries = 0;
      if (!feasible)
        violated = -2;
    }
    if (feasible && !node && !parentModel_ && !numberNodes_
      && !keepGoing && cutPoolFilterSettings_.rootScope) {
      // Protect non-generator and must-call-again cuts; compact attribution
      // using original positions returned by the selector.
      std::vector< double > effectiveness(theseCuts.sizeRowCuts());
      for (int k = 0; k < theseCuts.sizeRowCuts(); ++k) {
        OsiRowCut *cut = theseCuts.rowCutPtr(k);
        effectiveness[k] = cut->effectiveness();
        const int tag = whichGenerator_[lastNumberCuts + k];
        const int generator = tag % 10000;
        if (generator < 0 || generator >= numberCutGenerators_
          || generator_[generator]->mustCallAgain())
          cut->setEffectiveness(COIN_DBL_MAX);
      }
      std::vector< int > survivors;
      const int before = theseCuts.sizeRowCuts();
      std::vector< int > originalTags;
      if (handler_->logLevel() > 1)
        originalTags.assign(whichGenerator_ + lastNumberCuts,
          whichGenerator_ + lastNumberCuts + before);
      cbcFilterGeneratedCuts(theseCuts, 0, solver_->getColSolution(),
        solver_->getNumCols(), solver_->getNumElements(), "root-round",
        cutPoolFilterSettings_, &survivors);
      for (int k = 0; k < static_cast< int >(survivors.size()); ++k) {
        whichGenerator_[lastNumberCuts + k] = whichGenerator_[lastNumberCuts + survivors[k]];
        theseCuts.rowCutPtr(k)->setEffectiveness(effectiveness[survivors[k]]);
      }
      if (handler_->logLevel() > 1) {
        printf("[root-selection] pass=%d candidates=%d kept=%d scope=%d score=%d",
          currentPassNumber_, before, theseCuts.sizeRowCuts(),
          cutPoolFilterSettings_.rootScope, cutPoolFilterSettings_.scoreMode);
        std::vector< int > generated(numberCutGenerators_, 0), kept(numberCutGenerators_, 0);
        for (int k = 0; k < before; ++k) {
          const int generator = originalTags[k] % 10000;
          if (generator >= 0 && generator < numberCutGenerators_)
            ++generated[generator];
        }
        for (int k = 0; k < theseCuts.sizeRowCuts(); ++k) {
          const int generator = whichGenerator_[lastNumberCuts + k] % 10000;
          if (generator >= 0 && generator < numberCutGenerators_)
            ++kept[generator];
        }
        for (int g = 0; g < numberCutGenerators_; ++g) {
          if (generated[g])
            printf(" %s=%d/%d", generator_[g]->cutGeneratorName(), kept[g], generated[g]);
        }
        printf("\n");
      }
    }
    // if (!feasible)
    // break;
    /*
          End of the loop to exercise each generator - try heuristics
          - unless at root node and first pass
        */
    if ((numberNodes_ || currentPassNumber_ != 1) && (!this->maximumSecondsReached())) {
      double *newSolution = new double[numberColumns];
      double heuristicValue = getCutoff();
      int found = -1; // no solution found
      int whereFrom = numberNodes_ ? 4 : 1;
      for (i = 0; i < numberHeuristics_; i++) {
        // skip if can't run here
        if (!heuristic_[i]->shouldHeurRun(whereFrom))
          continue;
        // At root (numberNodes_==0), this is the "intermediate cut round"
        // moment (hook 'c'); tree-node calls (numberNodes_>0) are governed
        // by minDepth_/whereFrom_ instead and are not subject to rootHooks().
        if (!numberNodes_ && !heuristic_[i]->runsAtRootHook('c'))
          continue;
        // see if heuristic will do anything
        double saveValue = heuristicValue;
        int ifSol = heuristic_[i]->solution(heuristicValue, newSolution);
        if (ifSol > 0) {
          // better solution found
          heuristic_[i]->incrementNumberSolutionsFound();
          found = i;
          incrementUsed(newSolution);
          lastHeuristic_ = heuristic_[found];
#ifdef HEURISTIC_INFORM
          printf("HEUR %s where %d A\n", lastHeuristic_->heuristicName(),
            whereFrom);
#endif
          // CBC_ROUNDING is symbolic; just says found by heuristic
          setBestSolution(CBC_ROUNDING, heuristicValue, newSolution);
          whereFrom |= 8; // say solution found
        } else if (ifSol < 0) {
          heuristicValue = saveValue;
        }
      }
      /*
              Did any of the heuristics turn up a new solution? Record it before
         we free the vector.
            */
      if (found >= 0) {
        phase_ = 4;
        CbcTreeLocal *tree = dynamic_cast< CbcTreeLocal * >(tree_);
        if (tree)
          tree->passInSolution(bestSolution_, heuristicValue);
      }
      delete[] newSolution;
    }
    CbcEventHandler *eventHandler = getEventHandler();
    if (eventHandler) {
      // Massage cuts??
      // save appData
      void *saveAppData = getApplicationData();
      // point to cuts
      setApplicationData(&theseCuts);
      eventHandler->event(CbcEventHandler::generatedCuts);
      setApplicationData(saveAppData);
    }
    int numberColumnCuts = theseCuts.sizeColCuts();
    int numberRowCuts = theseCuts.sizeRowCuts();
    if (violated >= 0)
      violated = numberRowCuts + numberColumnCuts;
    /*
          Apply column cuts (aka bound tightening). This may be partially
       redundant for column cuts returned by CglProbing, as generateCuts
       installs bounds from CglProbing when it determines it can fix a variable.

          TODO: Looks like the use of violated has evolved. The value set above
       is completely ignored. All that's left is violated == -1 indicates some
                cut is violated, violated == -2 indicates infeasibility. Only
                infeasibility warrants exceptional action.

          TODO: Strikes me that this code will fail to detect infeasibility,
       because the breaks escape the inner loops but the outer loop keeps going.
                Infeasibility in an early cut will be overwritten if a later cut
       is merely violated.
        */
    if (numberColumnCuts) {

#ifdef CBC_DEBUG
      double *oldLower = new double[numberColumns];
      double *oldUpper = new double[numberColumns];
      memcpy(oldLower, cbcColLower_, numberColumns * sizeof(double));
      memcpy(oldUpper, cbcColUpper_, numberColumns * sizeof(double));
#endif

      double integerTolerance = getDblParam(CbcIntegerTolerance);
      for (int i = 0; i < numberColumnCuts; i++) {
        const OsiColCut *thisCut = theseCuts.colCutPtr(i);
        const CoinPackedVector &lbs = thisCut->lbs();
        const CoinPackedVector &ubs = thisCut->ubs();
        int j;
        int n;
        const int *which;
        const double *values;
        n = lbs.getNumElements();
        which = lbs.getIndices();
        values = lbs.getElements();
        for (j = 0; j < n; j++) {
          int iColumn = which[j];
          double value = cbcColSolution_[iColumn];
#if CBC_DEBUG > 1
          printf("%d %g %g %g %g\n", iColumn, oldLower[iColumn],
            cbcColSolution_[iColumn], oldUpper[iColumn], values[j]);
#endif
          solver_->setColLower(iColumn, values[j]);
          if (value < values[j] - integerTolerance)
            violated = -1;
          if (values[j] > cbcColUpper_[iColumn] + integerTolerance) {
            // infeasible
            violated = -2;
            break;
          }
        }
        n = ubs.getNumElements();
        which = ubs.getIndices();
        values = ubs.getElements();
        for (j = 0; j < n; j++) {
          int iColumn = which[j];
          double value = cbcColSolution_[iColumn];
#if CBC_DEBUG > 1
          printf("%d %g %g %g %g\n", iColumn, oldLower[iColumn],
            cbcColSolution_[iColumn], oldUpper[iColumn], values[j]);
#endif
          solver_->setColUpper(iColumn, values[j]);
          if (value > values[j] + integerTolerance)
            violated = -1;
          if (values[j] < cbcColLower_[iColumn] - integerTolerance) {
            // infeasible
            violated = -2;
            break;
          }
        }
      }
#ifdef CBC_DEBUG
      delete[] oldLower;
      delete[] oldUpper;
#endif
    }
    /*
          End installation of column cuts. The break here escapes the
       numberTries loop.
        */
    if (violated == -2 || !feasible) {
      // infeasible
      feasible = false;
      violated = -2;
      // A resolve cut short by the deadline also lands here; that is no
      // proof of infeasibility, and the end of branchAndBound reports it
      // as a time limit.
      if (!numberNodes_ && !resolveHitTimeLimit(solver_) && !maximumSecondsReached())
        messageHandler()->message(CBC_INFEAS, messages()) << CoinMessageEol;
      break;
    }
    /*
          Now apply the row (constraint) cuts. This is a bit more work because
       we need to obtain and augment the current basis.

          TODO: Why do this work, if there are no row cuts? The current basis
       will do just fine.
        */
    int numberRowsNow = solver_->getNumRows();
#ifndef NDEBUG
    assert(numberRowsNow == numberRowsAtStart + lastNumberCuts);
#else
    // ? maybe clue to threaded problems
    if (numberRowsNow != numberRowsAtStart + lastNumberCuts) {
      fprintf(stderr,
        "*** threaded error - numberRowsNow(%d) != "
        "numberRowsAtStart(%d)+lastNumberCuts(%d)\n",
        numberRowsNow, numberRowsAtStart, lastNumberCuts);
      fprintf(stdout,
        "*** threaded error - numberRowsNow(%d) != "
        "numberRowsAtStart(%d)+lastNumberCuts(%d)\n",
        numberRowsNow, numberRowsAtStart, lastNumberCuts);
      abort();
    }
#endif
    int numberToAdd = theseCuts.sizeRowCuts();
    numberNewCuts_ = lastNumberCuts + numberToAdd;
    // resize whichGenerator
    resizeWhichGenerator(lastNumberCuts, numberNewCuts_);
    /*
          Now actually add the row cuts and reoptimise.

          Install the cuts in the solver using applyRowCuts and
          augment the basis with the corresponding slack. We also add each row
       cut to the set of row cuts (cuts.insert()) supplied as a parameter. The
       new basis must be set with setWarmStart().

          TODO: Seems to me the original code could allocate addCuts with size
       0, if numberRowCuts was 0 and numberColumnCuts was nonzero. That might
                explain the memory fault noted in the comment by AJK.
       Unfortunately, just commenting out the delete[] results in massive memory
       leaks. Try a revision to separate the row cut case. Why do we need
       addCuts at all? A typing issue, apparently: OsiCut vs. OsiRowCut.

          TODO: It looks to me as if numberToAdd and numberRowCuts are identical
       at this point. Confirm & get rid of one of them.

          TODO: Any reason why the three loops can't be consolidated?
        */
    const OsiRowCut **addCuts = nullptr;
    if (numberRowCuts > 0 || numberColumnCuts > 0) {
      if (numberToAdd > 0) {
        int i;
        int *whichGenerator = whichGenerator_ + lastNumberCuts;
        // Faster to add all at once
        addCuts = new const OsiRowCut *[numberToAdd];
        for (i = 0; i < numberToAdd; i++) {
          addCuts[i] = &theseCuts.rowCut(i);
          whichGenerator[i] = 90;
        }
        if ((specialOptions_ & 262144) != 0 && !parentModel_) {
          // save
          for (i = 0; i < numberToAdd; i++)
            storedRowCuts_->addCut(*addCuts[i]);
        }
        solver_->applyRowCuts(numberToAdd, addCuts);
        CoinWarmStartBasis *basis = dynamic_cast< CoinWarmStartBasis * >(solver_->getWarmStart());
        assert(basis != nullptr); // make sure not volume
        /* dylp bug

                  Consistent size used by OsiDylp as sanity check. Implicit
           resize seen as an error. Hence this call to resize is necessary.
                */
        basis->resize(numberRowsAtStart + numberNewCuts_, numberColumns);
        for (i = 0; i < numberToAdd; i++) {
          basis->setArtifStatus(numberRowsNow + i, CoinWarmStartBasis::basic);
        }
        if (solver_->setWarmStart(basis) == false) {
          throw CoinError("Fail setWarmStart() after cut installation.",
            "solveWithCuts", "CbcModel");
        }
        delete basis;
      }
      // solver_->setHintParam(OsiDoDualInResolve,false,OsiHintTry);
      {
#ifdef CBC_TIMING_ROOT_RESOLVE
        // Timed for lastCutRoundResolveTime()/cbcFilterGeneratedCuts(): this
        // is the actual LP reoptimisation cost of the cuts just installed.
        // NOT used to steer any live decision (CPU timing measured
        // mid-solve is noisy/non-reproducible under system load) -- purely
        // an offline research signal, logged per round below when
        // requested, to correlate against static/pre-computable instance
        // features (rows, cols, nz, density, ...) for offline tuning of
        // the cutFilter* gates. Never read back to change behaviour
        // within the same run.
        double resolveStart = CoinCpuTime();
#endif
        feasible = (resolve(node ? node->nodeInfo() : nullptr, 2) != 0);
        if (feasible && solver_->isProvenOptimal())
          lastSolvedObjective = solver_->getObjValue() * direction;
#ifdef CBC_TIMING_ROOT_RESOLVE
        lastCutRoundResolveTime_ = CoinCpuTime() - resolveStart;
        if (!node && getenv("CBC_LOG_ROOT_RESOLVE_TIME")) {
          fprintf(stderr, "CBC_ROOT_RESOLVE_TIME pass=%d rows=%d cols=%d resolveTime=%.6f\n",
            currentPassNumber_, solver_->getNumRows(), solver_->getNumCols(),
            lastCutRoundResolveTime_);
        }
#endif
      }
      // solver_->setHintParam(OsiDoDualInResolve,true,OsiHintTry);
      if (maximumSecondsReached()) {
        numberTries = -1000; // exit
        feasible = false;
        delete[] addCuts;
        break;
      }
#ifdef CBC_DEBUG
      printf("Obj value after cuts %g %d rows\n", solver_->getObjValue(),
        solver_->getNumRows());
      if (onOptimalPath && !solver_->isDualObjectiveLimitReached())
        assert(feasible);
#endif
    }
    /*
          No cuts. Cut short the cut generation (numberTries) loop.
        */
    else if (numberLastAttempts > 2 || experimentBreak < 2) {
      numberTries = 0;
    }
    /*
          If the problem is still feasible, first, call takeOffCuts() to remove
       cuts that are now slack. takeOffCuts() will call the solver to reoptimise
       if that's needed to restore a valid solution.

          Next, see if we should quit due to diminishing returns:
            * we've tried three rounds of cut generation and we're getting
              insufficient improvement in the objective; or
            * we generated no cuts; or
            * the solver declared optimality with 0 iterations after we added
       the cuts generated in this round. If we decide to keep going, prep for
       the next iteration.

          It just seems more safe to tell takeOffCuts() to call resolve(), even
       if we're not continuing cut generation. Otherwise code executed between
       here and final disposition of the node will need to be careful not to
       access the lp solution. It can happen that we lose feasibility in
       takeOffCuts --- numerical jitters when the cutoff bound is epsilon less
       than the current best, and we're evaluating an alternative optimum.

          TODO: After successive rounds of code motion, there seems no need to
                distinguish between the two checks for aborting the cut
       generation loop. Confirm and clean up.
        */
    if (feasible) {
      int cutIterations = solver_->getIterationCount();
      if (numberOldActiveCuts_ + numberNewCuts_ && (numberNewCuts_ || doCutsNow(1))) {
        OsiCuts *saveCuts = node ? nullptr : &slackCuts;
        int nDel = takeOffCuts(cuts, resolveAfterTakeOffCuts_, saveCuts,
          numberToAdd, addCuts);
        if (nDel)
          lastNumberCuts2_ = 0;
        if (solver_->isDualObjectiveLimitReached() && resolveAfterTakeOffCuts_) {
          feasible = false;
#ifdef CBC_DEBUG
          double z = solver_->getObjValue();
          double cut = getCutoff();
          printf("Lost feasibility by %g in takeOffCuts; z = %g, cutoff = %g\n",
            z - cut, z, cut);
#endif
        }
      }
      delete[] addCuts;
      if (feasible) {
        numberRowsAtStart = numberOldActiveCuts_ + numberRowsAtContinuous_;
        lastNumberCuts = numberNewCuts_;
        double thisObj = direction * solver_->getObjValue();
        bool badObj = (allowZeroIterations)
          ? thisObj < cut_obj[0] + minimumDrop
          : thisObj < cut_obj[CUT_HISTORY - 1] + minimumDrop;
        // Compute maximum number of bad passes
        if (minimumDrop > 0.0) {
          if (increaseDrop) {
            // slowly increase minimumDrop; breakpoints are rule-of-thumb
            if (currentPassNumber_ == 13)
              minimumDrop = std::max(1.5 * minimumDrop, 1.0e-5 * fabs(thisObj));
            else if (currentPassNumber_ > 20 && (currentPassNumber_ % 5) == 0)
              minimumDrop = std::max(1.1 * minimumDrop, 1.0e-5 * fabs(thisObj));
            else if (currentPassNumber_ > 50)
              minimumDrop = std::max(1.1 * minimumDrop, 1.0e-5 * fabs(thisObj));
          }
          int nBadPasses = 0;
          // The standard way of determining escape
          if (!experimentBreak) {
            double test = 0.01 * minimumDrop;
            double goodDrop = COIN_DBL_MAX;
            for (int j = CUT_HISTORY - 1; j >= 0; j--) {
              if (thisObj - cut_obj[j] < test) {
                nBadPasses++;
              } else {
                goodDrop = (thisObj - cut_obj[j]) / static_cast< double >(nBadPasses + 1);
                break;
              }
            }
            maximumBadPasses = std::max(maximumBadPasses, nBadPasses);
            if (nBadPasses < maximumBadPasses && goodDrop > minimumDrop)
              badObj = false; // carry on
          } else {
            // Experimental escape calculations
            // if (currentPassNumber_==13||currentPassNumber_>50)
            // minimumDrop = std::max(1.5*minimumDrop,1.0e-5*fabs(thisObj));
            double test = 0.1 * minimumDrop;
            double goodDrop = (thisObj - cut_obj[0]) / static_cast< double >(CUT_HISTORY);
            double objValue = thisObj;
            for (int j = CUT_HISTORY - 1; j >= 0; j--) {
              if (objValue - cut_obj[j] < test) {
                nBadPasses++;
                objValue = cut_obj[j];
              } else {
                break;
              }
            }
#if CBC_USEFUL_PRINTING > 12
            if (!parentModel_ && !numberNodes_)
              printf("badObj %s nBad %d maxBad %d goodDrop %g minDrop %g "
                     "thisDrop %g obj %g\n",
                badObj ? "true" : "false", nBadPasses, maximumBadPasses,
                goodDrop, minimumDrop, thisObj - cut_obj[CUT_HISTORY - 1],
                solver_->getObjValue());
#endif
            maximumBadPasses = std::max(maximumBadPasses, nBadPasses);
            if (nBadPasses < 2 || goodDrop > 2.0 * minimumDrop) {
              if (experimentBreak <= 2 || goodDrop > 0.1 * minimumDrop)
                badObj = false; // carry on
            }
            if (experimentBreak > 1 && goodDrop < minimumDrop)
              numberLastAttempts++;
          }
        }
        if (rootDropPatience) {
          const double drop = thisObj - cut_obj[CUT_HISTORY - 1];
          if (drop < minimumDrop)
            ++consecutiveRootDropMisses;
          else
            consecutiveRootDropMisses = 0;
          badObj = badObj && consecutiveRootDropMisses >= rootCutDropPatience_;
          if (handler_->logLevel() > 1)
            printf("[root-drop] pass=%d drop=%.17g minimumDrop=%.17g misses=%d patience=%d\n",
              currentPassNumber_, drop, minimumDrop, consecutiveRootDropMisses, rootCutDropPatience_);
        }
        // magic numbers, they seemed reasonable; there's a possibility here of
        // going more than nominal number of passes if we're doing really well.
        if (numberTries == 1 && currentDepth_ < 12 && currentPassNumber_ < 10) {
          double drop[12] = { 1.0, 2.0, 3.0, 10.0, 10.0, 10.0,
            10.0, 20.0, 100.0, 100.0, 1000.0, 1000.0 };
          if (thisObj - lastObjective > drop[currentDepth_] * minimumDrop) {
            numberTries++;
#if CBC_USEFUL_PRINTING > 1
            // printf("drop %g %g
            // %d\n",thisObj,lastObjective,currentPassNumber_);
#endif
          }
        }
        for (int j = 0; j < CUT_HISTORY - 1; j++)
          cut_obj[j] = cut_obj[j + 1];
        cut_obj[CUT_HISTORY - 1] = thisObj;
        bool allowEarlyTermination = currentPassNumber_ >= 10;
        if (currentDepth_ > 10 || (currentDepth_ > 5 && numberColumns > 200))
          allowEarlyTermination = true;
        // if (badObj && (currentPassNumber_ >= 10 || (currentDepth_>10))
        if (badObj && allowEarlyTermination
          //&&(currentPassNumber_>=10||lastObjective>firstObjective)
          && !keepGoing) {
          numberTries = 0;
        }
        if ((numberRowCuts + numberColumnCuts == 0 || (cutIterations == 0 && !allowZeroIterations))
          && (!rootDropPatience || consecutiveRootDropMisses >= rootCutDropPatience_)) {
          // maybe give it one more try
          if (numberLastAttempts > 2 || currentDepth_ || experimentBreak < 2)
            numberTries = 0;
          else
            numberLastAttempts++;
          if (!currentDepth_ && (specialOptions_ & 2048) == 0 && (moreSpecialOptions2_ & (7 * 33554432)) == 7 * 33554432
            && currentPassNumber_ < 99999) {
            numberTries = 6;
            // printf("Trying lagrangean\n");
            currentPassNumber_ += 100000;
          }
        }
        if (numberTries > 0) {
#ifndef MORE_DJ_FIXING
          reducedCostFix();
#endif
          lastObjective = direction * solver_->getObjValue();
        }
      }
    } else {
      // not feasible
      delete[] addCuts;
    }
    /*
          We've lost feasibility --- this node won't be referencing the cuts
       we've been collecting, so decrement the reference counts.
        */
    if (!feasible) {
      int i;
      if (currentNumberCuts_) {
        lockThread();
        for (i = 0; i < currentNumberCuts_; i++) {
          // take off node
          if (addedCuts_[i]) {
            if (!addedCuts_[i]->decrement())
              delete addedCuts_[i];
            addedCuts_[i] = nullptr;
          }
        }
        unlockThread();
      }
      numberTries = 0;
      keepGoing = false;
    }
    if (numberRowCuts == 0 && numberColumnCuts == 0 && (moreSpecialOptions2_ & 65536) != 0) {
      numberTries = 0;
      keepGoing = false;
    }
    if (numberTries == 0 && feasible && !keepGoing && !parentModel_ && !numberNodes_) {
      for (int i = 0; i < numberCutGenerators_; i++) {
        if (generator_[i]->whetherCallAtEnd()
          && !generator_[i]->whetherInMustCallAgainMode()
          && currentPassNumber_ < 9999) {
          // give it some goes and switch off
          numberTries = (saveNumberTries + 4) / 5;
          generator_[i]->setWhetherCallAtEnd(false);
        }
      }
#ifdef CBC_LAGRANGEAN_SOLVERS
      if (!numberTries && (moreSpecialOptions2_ & (268435456 | 536870912)) != 0) {
        // one last go or one first go
        int typeGo;
        if ((moreSpecialOptions2_ & 536870912) != 0) {
          moreSpecialOptions2_ &= ~536870912;
          typeGo = 1;
        } else {
          typeGo = 2;
          moreSpecialOptions2_ &= ~268435456;
        }
        OsiCuts cuts;
        int numberNew = oneLastGoAtCuts(cuts, typeGo);
        int numberColumnCuts = cuts.sizeColCuts();
        if (numberNew || numberColumnCuts) {
          char printLine[100];
          sprintf(printLine, "%d row cuts and %d column cuts created by final pass", numberNew, numberColumnCuts);
          messageHandler()->message(CBC_FPUMP1, messages())
            << printLine << CoinMessageEol;
        }
        if (numberColumnCuts) {
          double integerTolerance = getDblParam(CbcIntegerTolerance);
          for (int i = 0; i < numberColumnCuts; i++) {
            const OsiColCut *thisCut = cuts.colCutPtr(i);
            const CoinPackedVector &lbs = thisCut->lbs();
            const CoinPackedVector &ubs = thisCut->ubs();
            int j;
            int n;
            const int *which;
            const double *values;
            n = lbs.getNumElements();
            which = lbs.getIndices();
            values = lbs.getElements();
            for (j = 0; j < n; j++) {
              int iColumn = which[j];
              solver_->setColLower(iColumn, values[j]);
            }
            n = ubs.getNumElements();
            which = ubs.getIndices();
            values = ubs.getElements();
            for (j = 0; j < n; j++) {
              int iColumn = which[j];
              solver_->setColUpper(iColumn, values[j]);
            }
          }
        }
        if (typeGo == 2) {
          if (numberNew) {
            // add to global cuts
            for (int i = 0; i < numberNew; i++) {
              OsiRowCut &rc = cuts.rowCut(i);
              globalCuts_.addCutIfNotDuplicate(rc);
            }
            numberTries = 1;
          }
        }
      }
#endif
    }
  } while ((numberTries > 0 || keepGoing) && (!this->maximumSecondsReached()) && !eventHappened_);
  /*
      End cut generation loop.
    */
  {
    // switch on
    for (int i = 0; i < numberCutGenerators_; i++)
      generator_[i]->setSwitchedOff(false);
  }
  // check feasibility.
  // If solution seems to be integer feasible calling setBestSolution
  // will eventually add extra global cuts which we need to install at
  // the nodes

  if (feasible && solverCharacteristics_->solutionAddsCuts()) { // check integer feasibility
    bool integerFeasible = true;
    const double *save = testSolution_;
    testSolution_ = solver_->getColSolution();
    // point to useful information
    OsiBranchingInformation usefulInfo = usefulInformation();
    for (int i = 0; i < numberObjects_ && integerFeasible; i++) {
      double infeasibility = object_[i]->checkInfeasibility(&usefulInfo);
      if (infeasibility)
        integerFeasible = false;
    }
    testSolution_ = save;
    // Consider the possibility that some alternatives here only make sense in
    // context of bonmin.
    if (integerFeasible) { // update
      double objValue = solver_->getObjValue();
      int numberGlobalBefore = globalCuts_.sizeRowCuts();
      // SOLUTION2 so won't up cutoff or print message
      setBestSolution(CBC_SOLUTION2, objValue, solver_->getColSolution(), 0);
      int numberGlobalAfter = globalCuts_.sizeRowCuts();
      int numberToAdd = numberGlobalAfter - numberGlobalBefore;
      if (numberToAdd > 0)
      // We have added some cuts say they are tight at that node
      // Basis and lp should already have been updated
      {
        feasible = (solver_->isProvenOptimal() && !solver_->isDualObjectiveLimitReached());
        if (feasible) {
          int numberCuts = numberNewCuts_ = cuts.sizeRowCuts();
          // possibly extend whichGenerator
          resizeWhichGenerator(numberCuts, numberToAdd + numberCuts);

          for (int i = numberGlobalBefore; i < numberGlobalAfter; i++) {
            whichGenerator_[numberNewCuts_++] = 20099;
#ifndef GLOBAL_CUTS_JUST_POINTERS
            cuts.insert(*globalCuts_.rowCutPtr(i));
#else
            OsiRowCut *rowCutPointer = globalCuts_.rowCutPtr(i);
            cuts.insert(rowCutPointer);
#endif
          }
          numberNewCuts_ = lastNumberCuts + numberToAdd;
          // now take off the cuts which are not tight anymore
          takeOffCuts(cuts, resolveAfterTakeOffCuts_, nullptr);
          if (solver_->isDualObjectiveLimitReached() && resolveAfterTakeOffCuts_) {
            feasible = false;
          }
        }
        if (!feasible) { // node will be fathomed
          lockThread();
          for (int i = 0; i < currentNumberCuts_; i++) {
            // take off node
            if (addedCuts_[i]) {
              if (!addedCuts_[i]->decrement())
                delete addedCuts_[i];
              addedCuts_[i] = nullptr;
            }
          }
          unlockThread();
        }
      }
    }
  }
  /*
    End of code block to check for a solution, when cuts may be added as a
    result of a feasible solution.

      Reduced cost fix at end. Must also check feasible, in case we've popped
    out because a generator indicated we're infeasible.
    */
  if (feasible && solver_->isProvenOptimal())
    reducedCostFix();
  // If at root node do heuristics
  doRootHeuristicsAfterCuts(feasible, node, numberColumns);
  // Up change due to cuts
  if (feasible)
    sumChangeObjective2_ += solver_->getObjValue() * solver_->getObjSenseInCbc() - objectiveValue;
  // if ((numberNodes_%100)==0)
  // printf("XXb sum obj changed by %g\n",sumChangeObjective2_);
#ifdef NODE_LOG
  int fatherNum = (node == nullptr) ? -1 : node->nodeNumber();
  double value = (node == nullptr) ? -1 : node->branchingObject()->value();
  string bigOne = (solver_->getIterationCount() > 30) ? "*******" : "";
  string way = (node == nullptr)
    ? ""
    : (node->branchingObject()->way()) == 1 ? "Down"
                                            : "Up";
  std::cout << "Node " << numberNodes_ << ", father " << fatherNum
            << ", #iterations " << solver_->getIterationCount()
            << ", sol value : " << solver_->getObjValue() << std::endl;
#endif
  // End of cut generation loop.
  if (!node && lastSolvedObjective > -COIN_DBL_MAX
    && lpStoppedOnTimeLimit(solver_, maximumSecondsReached()))
    bestPossibleObjective_ = std::max(bestPossibleObjective_, lastSolvedObjective);
  tuneCutGeneratorFrequency(cuts, fullScan, direction, startObjective,
    numberRowsAtStart, numberColumns, numberElementsAtStart, feasible,
    onOptimalPath);

#ifdef CHECK_CUT_COUNTS
  if (feasible) {
    CoinWarmStartBasis *basis = dynamic_cast< CoinWarmStartBasis * >(solver_->getWarmStart());
    printf("solveWithCuts: Number of rows at end (only active cuts) %d\n",
      numberRowsAtContinuous_ + numberNewCuts_ + numberOldActiveCuts_);
    basis->print();
    delete basis;
  }
#endif
#ifdef CHECK_KNOWN_SOLUTION
  if (onOptimalPath && (solver_->isDualObjectiveLimitReached() || !feasible)) {
    printf("help\n");
  }
#endif
#ifdef CBC_DEBUG
  if (onOptimalPath && !solver_->isDualObjectiveLimitReached())
    assert(feasible);
#endif
  if (clpSolver)
    clpSolver->setSpecialOptions(saveClpOptions);
#ifdef CBC_THREAD
  // Get rid of all threaded stuff
  if (master) {
    master->stopThreads(0);
    delete master;
  }
#endif
  // make sure pointers are up to date
  setPointers(solver_);

  return feasible;
}

/*
  Run the root-node heuristics once a round of cut generation is complete.

  Called from solveWithCuts. Does nothing unless we are still at the root and
  within the time limit, so the guard lives here rather than at the call site.

  Any cuts that came back slack are dropped first, then either the two-phase
  parallel schedule or the plain sequential loop over heuristic_[] runs.
  currentPassNumber_ is set to a sentinel across the call so that heuristics
  can tell they are being run from here.
*/
void CbcModel::doRootHeuristicsAfterCuts(bool feasible, CbcNode *node,
  int numberColumns)
{
  // Removing slack rows invalidates the LP status; retain a completed
  // infeasibility/cutoff proof (or an interrupted solve) when no heuristics run.
  if (!feasible)
    return;
  if (!numberNodes_ && !maximumSecondsReached()) {
    // First see if any cuts are slack
    int numberRows = solver_->getNumRows();
    int numberAdded = numberRows - numberRowsAtContinuous_;
    if (numberAdded) {
      CoinWarmStartBasis *basis = dynamic_cast< CoinWarmStartBasis * >(solver_->getWarmStart());
      assert(basis != nullptr);
      int *added = new int[numberAdded];
      int nDelete = 0;
      for (int j = numberRowsAtContinuous_; j < numberRows; j++) {
        if (basis->getArtifStatus(j) == CoinWarmStartBasis::basic) {
          // printf("%d slack!\n",j);
          added[nDelete++] = j;
        }
      }
      if (nDelete) {
        solver_->deleteRows(nDelete, added);
      }
      delete[] added;
      delete basis;
    }
    // mark so heuristics can tell
    int savePass = currentPassNumber_;
    currentPassNumber_ = 999999;
    double *newSolution = new double[numberColumns];
    double heuristicValue = getCutoff();
    int found = -1; // no solution found
    if (feasible) {
      if ((useRootHeuristicSchedule_ || sppGraspRootSequence_) && !node) {
        // Use the configured root schedule (sequential for explicit
        // SppGrasp/FPump sequences) after cuts at root.
        CbcRootHeuristicSchedule schedule(*this);
        schedule.setSequentialCalls(sppGraspRootSequence_);
        schedule.setPumpGuide(sppGraspPumpGuide_);
        schedule.setPumpOnlyWithoutIncumbent(
          sppGraspFpumpOnlyWithoutIncumbent_);
        schedule.setMaxSolutionsPhase1(sppGraspRootSequence_ ? 2 : 1);
        schedule.setNumThreads(numberThreads_);
        int nFound = schedule.run('C');
        if (nFound > 0)
          found = 0;
        // Add conflict cuts discovered during diving to the LP
        addDiveConflictCuts(schedule);
      } else {
      int whereFrom = node ? 3 : 2;
      // Order+hook filtering only applies at the true root (node == nullptr,
      // rootHooks() 'C' == after root cut generation); tree-node heuristic
      // calls (node != nullptr) are unaffected, exactly as before.
      std::vector< int > heurOrder(numberHeuristics_);
      for (int k = 0; k < numberHeuristics_; k++)
        heurOrder[k] = k;
      if (!node)
        std::stable_sort(heurOrder.begin(), heurOrder.end(),
          [this](int a, int b) { return heuristic_[a]->order() < heuristic_[b]->order(); });
      for (int k = 0; k < numberHeuristics_; k++) {
        int i = heurOrder[k];
        // skip if can't run here
        if (!heuristic_[i]->shouldHeurRun(whereFrom))
          continue;
        if (!node && !heuristic_[i]->runsAtRootHook('C'))
          continue;
        // see if heuristic will do anything
        double saveValue = heuristicValue;
        int ifSol = heuristic_[i]->solution(heuristicValue, newSolution);
        if (ifSol > 0) {
          // better solution found
          heuristic_[i]->incrementNumberSolutionsFound();
          found = i;
          incrementUsed(newSolution);
          lastHeuristic_ = heuristic_[found];
#ifdef HEURISTIC_INFORM
          printf("HEUR %s where %d B\n", lastHeuristic_->heuristicName(),
            whereFrom);
#endif
          setBestSolution(CBC_ROUNDING, heuristicValue, newSolution);
          whereFrom |= 8; // say solution found
        } else {
          heuristicValue = saveValue;
        }
      }
      } // end else (sequential path)
    }
    currentPassNumber_ = savePass;
    if (found >= 0) {
      phase_ = 4;
    }
    delete[] newSolution;
  }
}

/*
  Consider whether to disable or adjust the frequency of use for any of the cut
  generators, now that a round of cut generation is over. Called from
  solveWithCuts, only when a full scan was requested.

  If the client specified a positive number for howOften, it will never change.
  If the original value was negative, it'll be converted to 1000000+|howOften|,
  and this value will be adjusted each time fullScan is true. Actual cut
  generation is performed every howOften%1000000 nodes; the 1000000 offset is
  just a convenient way to specify that the frequency is adjustable.

  During cut generation, we recorded the number of cuts produced by each
  generator for this node. For all cuts, whichGenerator records the generator
  that produced a cut.

  TODO: All this should probably be hidden in a method of the CbcCutGenerator
  class. lh:
  TODO: Can the loop that scans over whichGenerator to accumulate per generator
  counts be replaced by values in countRowCuts and countColumnCuts?

  << I think the answer is yes, but not the other way 'round. Row and column
     cuts are block interleaved in whichGenerator. >>

  The root is automatically a full scan interval. At the root, decide if we're
  going to do cuts in the tree, and whether we should keep the cuts we have.

  Codes for willBeCutsInTree:
  -1: no cuts in tree and currently active cuts seem ineffective; delete them
   0: no cuts in tree but currently active cuts seem effective; make them into
      architecturals (faster than treating them as cuts)
   1: cuts will be generated in the tree; currently active cuts remain as cuts
  -lh
*/
void CbcModel::tuneCutGeneratorFrequency(OsiCuts &cuts, int fullScan,
  double direction, double startObjective, int numberRowsAtStart,
  int numberColumns, CoinBigIndex numberElementsAtStart, bool feasible,
  bool onOptimalPath)
{
#ifndef CHECK_KNOWN_SOLUTION
  // onOptimalPath is read only inside CHECK_KNOWN_SOLUTION blocks below
  (void)onOptimalPath;
#endif
  if (fullScan && numberCutGenerators_) {
    /* If cuts just at root node then it will probably be faster to
           update matrix and leave all in */
    int willBeCutsInTree = 0;
    double thisObjective = solver_->getObjValue() * direction;
    // A resolve cut short by the time limit has no meaningful objective; report
    // the bound solveWithCuts kept from the last LP it solved.
    if (!numberNodes_ && lpStoppedOnTimeLimit(solver_, maximumSecondsReached()))
      thisObjective = bestPossibleObjective_;
    // get sizes
    int numberRowsAdded = solver_->getNumRows() - numberRowsAtStart;
    CoinBigIndex numberElementsAdded = solver_->getNumElements() - numberElementsAtStart;
    double densityNew = numberRowsAdded
      ? (static_cast< double >(numberElementsAdded)) / static_cast< double >(numberRowsAdded)
      : 0.0;
    /*
          If we're at the root, and we added cuts, and the cuts haven't changed
       the objective, and the cuts resulted in a significant increase (> 20%) in
       nonzero coefficients, do no cuts in the tree and ditch the current cuts.
       They're not cost-effective.
        */
    if (!numberNodes_) {
      if (!parentModel_) {
        // printf("%d global cuts\n",globalCuts_.sizeRowCuts()) ;
#ifdef CHECK_KNOWN_SOLUTION
        if ((specialOptions_ & 1) != 0) {
          // specialOptions_ &= ~1;
          int numberCuts = globalCuts_.sizeRowCuts();
          const OsiRowCutDebugger *debugger = continuousSolver_->getRowCutDebugger();
          if (debugger) {
            for (int i = 0; i < numberCuts; i++) {
              OsiRowCut *cut = globalCuts_.rowCutPtr(i);
              if (debugger->invalidCut(*cut)) {
                continuousSolver_->applyRowCuts(1, cut);
                continuousSolver_->writeMps("bad");
                printf("BAD cut\n");
              }
              // CoinAssert (!debugger->invalidCut(*cut));
            }
          }
        }
#endif
      }
      // solver_->writeMps("second");
      if (numberRowsAdded)
        handler_->message(CBC_CUTS_STATS, messages_)
          << numberRowsAdded << densityNew << CoinMessageEol;
      if (thisObjective - startObjective < 1.0e-5 && numberElementsAdded > 0.2 * numberElementsAtStart)
        willBeCutsInTree = -1;
      /*
            999999 and 999998 are `decide for me' sentinels; turn one into a
         concrete tree cut frequency and set the root pass budget to match.
         999998 comes from CbcSolver (strategy/experiment flags) and from every
         smallBranchAndBound sub-model in CbcHeuristic; 999999 only from an
         explicit setWhenCuts. doCutsNow() decodes what we store here: nonzero
         low five digits mean no cuts below depth 10, and value/1000000 - 1 is
         the `shallow' depth through which cuts stay on. So of the four codes
         below the larger keeps cuts on deeper (shallow 4, 7, 9, 10), and where
         the two sentinels differ 999998 always takes the deeper one:

              objective gain  elements +>20%  passes<maxAtRoot   999999 / 999998
              none            yes             -                 5000010 / 5000010
              none            no              -                 8000008 / 10000004
              some            -               yes               8000008 / 10000004
              some            -               no               10000004 / 11000002

         The first three rows halve the pass budget; the last raises it to at
         least 2.
          */
      int whenC = whenCuts_;
      if (whenC == 999999 || whenC == 999998) {
        // 999998 takes the deeper code wherever the two differ
        bool moreCutsInTree = (whenC == 999998);
#if CBC_USEFUL_PRINTING > 1
        int maxPass = maximumCutPasses_;
#endif
        if (thisObjective - startObjective < 1.0e-5) {
          // No change in objective function
          if (numberElementsAdded > 0.2 * numberElementsAtStart) {
            whenCuts_ = 5000010;
          } else {
            whenCuts_ = moreCutsInTree ? 10000004 : 8000008;
          }
          maximumCutPasses_ = std::max(maximumCutPasses_ >> 1, 1);
        } else {
          // Objective changed
          if (currentPassNumber_ < std::abs(maximumCutPassesAtRoot_)) {
            whenCuts_ = moreCutsInTree ? 10000004 : 8000008;
            maximumCutPasses_ = std::max(maximumCutPasses_ >> 1, 1);
          } else {
            whenCuts_ = moreCutsInTree ? 11000002 : 10000004;
            maximumCutPasses_ = std::max(maximumCutPasses_, 2);
          }
        }
        // Set bit to say don't try too hard if seems reasonable
        if (maximumCutPasses_ <= 5)
          whenCuts_ += 100000;
#if CBC_USEFUL_PRINTING > 1
        printf("changing whenCuts from %d to %d and cutPasses from %d to %d "
               "objchange %g\n",
          whenC, whenCuts_, maxPass, maximumCutPasses_,
          thisObjective - startObjective);
#endif
      }
    }
    // Root node or every so often - see what to turn off
    /*
          Hmmm ... > -90 for any generator will overrule previous decision to do
       no cuts in tree and delete existing cuts.
        */
    int i;
    for (i = 0; i < numberCutGenerators_; i++) {
      int howOften = generator_[i]->howOften();
      if (howOften > -90)
        willBeCutsInTree = 0;
    }
    if (!numberNodes_) {
      handler_->message(CBC_ROOT, messages_)
        << numberNewCuts_ << trueObjValue(startObjective) << trueObjValue(thisObjective)
        << currentPassNumber_ % 100000 << CoinMessageEol;
#ifdef CBC_NAMES_FOR_COMPARE
      if ((specialOptions_ & 2048) == 0) {
        OsiClpSolverInterface *solver = dynamic_cast< OsiClpSolverInterface * >(solver_);
        ClpSimplex *simplex = solver->getModelPtr();
        int numberRows = simplex->numberRows();
        int numberColumns = simplex->numberColumns();
        const double *lower = simplex->columnLower();
        const double *upper = simplex->columnUpper();
        int numberFixed = 0;
        for (int i = 0; i < numberColumns; i++) {
          if (lower[i] == upper[i])
            numberFixed++;
        }
        if (simplex->problemName() != "") // skip if in multiple solvers
          printf("CbC %s after cuts %d rows, %d columns fixed, obj %g\n",
            simplex->problemName().c_str(), numberRows,
            numberFixed, simplex->objectiveValue());
      }
#endif
      // do heuristics again! if feasibility pump still exists
      if ((specialOptions_ & 33554432) != 0 && !parentModel_) {
        specialOptions_ &= ~33554432;
        doHeuristicsAtRoot();
      }
      if (eventHandler_)
        eventHandler_->event(CbcEventHandler::afterRootCuts);
    }
    /*
          Count the number of cuts produced by each cut generator on this call.
       Not clear to me that the accounting is equivalent here. whichGenerator_
       records the generator for column and row cuts. So unless numberNewCuts is
       row cuts only, we're double counting for JUST_ACTIVE. Note too the
       multiplier applied to column cuts.
        */
    if (!numberNodes_) {
      double value = std::max(minimumDrop_, 0.005 * (thisObjective - startObjective) / static_cast< double >(currentPassNumber_));
      if (numberColumns < 200)
        value = std::max(minimumDrop_, 0.1 * value);
#if CBC_USEFUL_PRINTING > 1
      printf("Minimum drop for cuts was %g, now is %g\n", minimumDrop_, value);
#endif
      minimumDrop_ = value;
    }
    int *count = new int[numberCutGenerators_];
    memset(count, 0, numberCutGenerators_ * sizeof(int));
    int numberActiveGenerators = 0;
    for (i = 0; i < numberNewCuts_; i++) {
      int iGenerator = whichGenerator_[i];
      // assert (iGenerator>=0);
      if (iGenerator >= 0)
        iGenerator = iGenerator % 10000;
      if (iGenerator >= 0 && iGenerator < numberCutGenerators_)
        count[iGenerator]++;
    }
    // add in any active cuts if at root node (for multiple solvers)
#ifdef CHECK_KNOWN_SOLUTION
    if (onOptimalPath && (solver_->isDualObjectiveLimitReached() || !feasible)) {
      printf("help 2\n");
    }
#endif
    if (!numberNodes_) {
      for (i = 0; i < numberCutGenerators_; i++)
        count[i] += generator_[i]->numberCutsActive();
    }
    double totalCuts = 0.0;
    // #define JUST_ACTIVE
    for (i = 0; i < numberCutGenerators_; i++) {
      if (generator_[i]->numberCutsInTotal() || generator_[i]->numberColumnCuts())
        numberActiveGenerators++;
#ifdef JUST_ACTIVE
      double value = count[i];
#else
      double value = generator_[i]->numberCutsInTotal();
#endif
      totalCuts += value;
    }
    /*
          Open up a loop to step through the cut generators and decide what (if
       any) adjustment should be made for calling frequency.

          The howOften values this loop reads and writes are encoded; the
       decoders are CbcCutGenerator::generateCuts and setHowOften. In summary:

            -100  off, permanently
             -99  root only
             -98  keep going while the objective keeps improving
               1  every node, and not subject to further adjustment
          k+1e6   every k nodes, and reconsider at the next full scan.
                  setHowOften keeps the +1e6 marker, capping probing at
                  SCANCUTS_PROBING; solveWithCuts then switches a probing
                  generator sitting at exactly 1000000+SCANCUTS_PROBING back
                  on if it produces anything on a full scan.

          Anything <= -100 or 0 makes generateCuts return immediately; any other
       negative value is treated as 1 there, so the negatives are markers for
       this function rather than intervals.
        */
    /* Note smallProblem is deliberately declared outside the loop and is
       overwritten inside it for a probing generator that produced cuts, so
       probing's own contribution is discounted from the threshold applied to
       every generator considered after it. Probing is registered first, so in
       practice this reduces the threshold for all the others. */
    double smallProblem = (0.2 * totalCuts) / static_cast< double >(numberActiveGenerators + 1.0e-100);
    for (i = 0; i < numberCutGenerators_; i++) {
      int howOften = generator_[i]->howOften();
      /*  Probing can be set to just do column cuts in treee.
            But if doing good then leave as on
            Ok, let me try to explain this. rowCuts = 3 says do disaggregation
         (1<<0) and coefficient (1<<1) cuts. But if the value is negative,
         CglProbing::generateCuts and generateCutsAndModify temporarily change
         it to 4 (1<<2) if we're in a search tree, and to -rowCuts_ if we're
         not, restoring the original on exit
         (Cgl/src/CglProbing/CglProbing.cpp, both near the saveRowCuts local).
         So -3 means "3 at the root, 4 in the tree", and that is the value Cbc's
         setup code installs in ten places (CbcSolverCutSetup.cpp:101,
         CbcSolver.cpp:7260, CbcStrategy.cpp:992, ...) -- the test below is the
         common case, not an oddity. Note CglProbing's own default is 1.

            Which does nothing to explain this next bit. We set a boolean,
         convert howOften to the code for `generate while objective is
         improving', and change over to `do everywhere'. Hmmm ... now I write it
         out, this makes sense in the context of the original comment. If we're
         doing well (objective improving) we'll keep probing fully active.

            */
      bool probingWasOnBut = false;
      CglProbing *probing = dynamic_cast< CglProbing * >(generator_[i]->generator());
      if (probing && !numberNodes_) {
        if (generator_[i]->numberCutsInTotal()) {
          // If large number of probing - can be biased
          smallProblem = (0.2 * (totalCuts - generator_[i]->numberCutsInTotal())) / static_cast< double >(numberActiveGenerators - 1 + 1.0e-100);
        }
        // In 2.10, -3 marked only the forceOnBut modes. Since 7254cd18 the
        // setup code uses -3 for every mode, so that probing makes only
        // column cuts in the tree, and this test caught every mode. Leave
        // out the two whose meaning it overrode: root only (-99), which this
        // turned into -98 (keep going in the tree while the objective
        // improves), and on (-1). The default ifmove (-98) and the force
        // modes (1) go on as before.
        if (probing->rowCuts() == -3 && howOften != -99 && howOften != -1) {
          probingWasOnBut = true;
          howOften = -98;
          probing->setRowCuts(3);
        }
      }
      /*
              Convert `as long as objective is improving' into `only at root' if
         we've decided cuts just aren't worth it.
            */
      if (willBeCutsInTree < 0 && howOften == -98)
        howOften = -99;
      /*
              And check to see if the objective is improving. But don't do the
         check if the user has specified some minimum number of cuts.

              This exclusion seems bogus, or at least counterintuitive. Why
         would a user suspect that setting a minimum cut limit would invalidate
         the objective check? Nor do I see the point in comparing the number of
         rows and columns in the second test.
            */
      if (!probing && howOften == -98 && !generator_[i]->numberShortCutsAtRoot() && generator_[i]->numberCutsInTotal()) {
        // switch off as no short cuts generated
        // printf("Switch off %s?\n",generator_[i]->cutGeneratorName());
        howOften = -99;
      }
      if (howOften == -98 && generator_[i]->switchOffIfLessThan() > 0) {
        if (thisObjective - startObjective < 0.005 * fabs(startObjective) + 1.0e-5)
          howOften = -99; // switch off
        if (thisObjective - startObjective < 0.1 * fabs(startObjective) + 1.0e-5 && 5 * solver_->getNumRows() < solver_->getNumCols())
          howOften = -99; // switch off
      }
      if (generator_[i]->maximumTries() != -1)
        howOften = std::min(howOften, -99); // switch off
      /*
              Below -99, this generator is switched off. There's no need to
         consider further. Then again, there was no point in persisting this
         far!
            */
      if (howOften < -99) {
        // may have been switched off - report
        if (!numberNodes_) {
          int n = generator_[i]->numberCutsInTotal();
          // Report even when n==0 if the generator burned non-trivial time:
          // a generator that produced nothing but spent real time is exactly
          // the case worth surfacing (silently dropping it here previously
          // hid, e.g., a 37s/190s CglRedSplit2 call that generated 0 cuts).
          bool tookNotableTime = generator_[i]->timing() && generator_[i]->timeInCutGenerator() > 0.01;
          if (n || tookNotableTime) {
            double average = 0.0;
            if (n) {
              average = generator_[i]->numberElementsInTotal();
              average /= n;
            }
            handler_->message(CBC_GENERATOR, messages_)
              << i << generator_[i]->cutGeneratorName() << n << average
              << generator_[i]->numberColumnCuts()
              << generator_[i]->numberCutsActive() + generator_[i]->numberColumnCuts();
            handler_->printing(generator_[i]->timing())
              << generator_[i]->timeInCutGenerator();
            handler_->message() << -100 << CoinMessageEol;
          }
        }
        continue;
      }
      /*
              Adjust, if howOften is adjustable.
            */
      if (howOften < 0 || howOften >= 1000000) {
        if (!numberNodes_) {
          /*
                      If root only, or objective improvement but no cuts
             generated, switch off. If it's just that the generator found no
             cuts at the root, give it one more chance.
                    */
          // If small number switch mostly off
#ifdef JUST_ACTIVE
          double thisCuts = count[i] + 5.0 * generator_[i]->numberColumnCuts();
#else
          double thisCuts = generator_[i]->numberCutsInTotal() + 5.0 * generator_[i]->numberColumnCuts();
#endif
          // Allow on smaller number if <-1
          if (generator_[i]->switchOffIfLessThan() < 0) {
            double multiplier[] = { 2.0, 5.0 };
            int iSwitch = -generator_[i]->switchOffIfLessThan() - 1;
            assert(iSwitch >= 0 && iSwitch < 2);
            thisCuts *= multiplier[iSwitch];
          }
          if (!thisCuts || howOften == -99) {
            if (howOften == -99 || howOften == -98) {
              howOften = -100;
            } else {
              howOften = 1000000 + SCANCUTS; // wait until next time
              if (probing) {
                // not quite so drastic
                howOften = 1000000 + 1;
                probing->setMaxLook(1);
                probing->setMaxProbe(123);
              }
            }
            /*
                          Not productive, but not zero either.
                        */
          } else if ((thisCuts + generator_[i]->numberColumnCuts() < smallProblem) && !generator_[i]->whetherToUse()) {
            /*
                          Not strong probing. (This used to also test
               `howOften != 1', but that can never be false here: the guard
               above admits only howOften < 0 or howOften >= 1000000, and the
               only assignments since then are in the sibling branch above.
               So the choice rests on probingWasOnBut alone.)
                        */
            if (!probingWasOnBut) {
              /*
                              No depth spec, or not adjustable every node.
                            */
              if (generator_[i]->whatDepth() < 0 || howOften != -1) {
                int k = static_cast< int >(sqrt(smallProblem / thisCuts));
                /*
                                  Not objective improvement, set to new
                   frequency, otherwise turn off.
                                */
                if (howOften != -98)
                  howOften = k + 1000000;
                else
                  howOften = -100;
                /*
                                  Depth spec, or adjustable every node. Force to
                   unadjustable every node.
                                */
              } else {
                howOften = 1;
              }
              /*
                              Strong probing, and only that -- see the note on
                 the test above. So this is the probing generator whose rowCuts
                 we switched from -3 to 3 at the top of the loop, and whose
                 howOften we set to -98. Its cuts look unproductive, but probing
                 also yields column cuts (bound tightenings), which are worth
                 having at every node regardless. Hence: run every node,
                 unadjustable, and clear probingWasOnBut so the block below
                 leaves rowCuts at 3 rather than restoring -3.
                            */
            } else {
              howOften = 1;
              // allow cuts
              probingWasOnBut = false;
            }
            /*
                          Productive cut generator. Say we'll do it every node,
               adjustable. But if the objective isn't improving, restrict that
               to every fifth depth level (whatDepth overrides howOften in
               generateCuts).
                        */
          } else {
            if (thisObjective - startObjective < 0.1 * fabs(startObjective) + 1.0e-5 && generator_[i]->whatDepth() < 0)
              generator_[i]->setWhatDepth(5);
            howOften = 1 + 1000000;
          }
        }
        /*
                  End root actions.

                  sumChangeObjective2_ is the objective change due to cuts. If
           we're getting much better results from branching over a large number
           of nodes, switch off cuts.

                  Except it doesn't, really --- it just puts off the decision
           'til the next full scan, when it'll put it off again unless cuts look
           better.
                */
        // If cuts useless switch off
        if (numberNodes_ >= 100000 && sumChangeObjective1_ > 2.0e2 * (sumChangeObjective2_ + 1.0e-12)) {
          howOften = 1000000 + SCANCUTS; // wait until next time
          // printf("switch off cut %d due to lack of use\n",i);
        }
      }
      /*
              Ok, that's the frequency adjustment bit.

              Now, if we're at the root, force probing back on at every node,
         for column cuts at least, even if it looks useless for row cuts. Notice
         that if it looked useful, the values set above mean we'll be doing
         strong probing in the tree subject to objective improvement.
            */
      if (!numberNodes_) {
        if (probingWasOnBut && howOften == -100) {
          probing->setRowCuts(-3);
          howOften = 1;
        }
        if (howOften == 1)
          generator_[i]->setWhatDepth(1);

        if (howOften >= 0 && generator_[i]->generator()->mayGenerateRowCutsInTree())
          willBeCutsInTree = 1;
      }
      /*
              Set the new frequency in the generator. If this is an adjustable
         frequency, use the value to set whatDepth.

              Hey! Seems like this could override the user's depth setting.
            */
      generator_[i]->setHowOften(howOften);
      int newFrequency = generator_[i]->howOften() % 1000000;
      // increment cut counts
      generator_[i]->incrementNumberCutsActive(count[i]);
      CglStored *stored = dynamic_cast< CglStored * >(generator_[i]->generator());
      if (stored && !generator_[i]->numberCutsInTotal())
        continue;
      double average = 0.0;
      int n = generator_[i]->numberCutsInTotal();
      if (n) {
        average = generator_[i]->numberElementsInTotal();
        average /= n;
      }
      if (handler_->logLevel() > 1 || !numberNodes_) {
        handler_->message(CBC_GENERATOR, messages_)
          << i
          << generator_[i]->cutGeneratorName()
          //<<generator_[i]->numberCutsInTotal()<<count[i]
          << n << average << generator_[i]->numberColumnCuts()
          << generator_[i]->numberCutsActive() + generator_[i]->numberColumnCuts();
        handler_->printing(!numberNodes_ && generator_[i]->timing())
          << generator_[i]->timeInCutGenerator();
        handler_->message() << newFrequency << CoinMessageEol;
      }
    }
    /*
          End loop to adjust cut generator frequency of use.
        */
    delete[] count;
    if (!numberNodes_) {
      // save statistics
      for (i = 0; i < numberCutGenerators_; i++) {
        generator_[i]->setNumberCutsAtRoot(generator_[i]->numberCutsInTotal());
        generator_[i]->setNumberActiveCutsAtRoot(
          generator_[i]->numberCutsActive());
      }
      /*
              Now I've reached the problem area. This is a problem only at the
         root node, so that should simplify the issue of finding a workable
         basis? Or maybe not.
            */
      if (willBeCutsInTree <= 0 && (moreSpecialOptions2_ & 16777216) == 0) {
        // Take off cuts
        cuts = OsiCuts();
        numberNewCuts_ = 0;
        if (!willBeCutsInTree) {
          // update size of problem
          numberRowsAtContinuous_ = solver_->getNumRows();
        } else {
          // willBeCutsInTree == -1: the cuts we have look ineffective, so
          // physically remove them rather than keeping them as architecturals
          int numberRows = solver_->getNumRows();
          int numberAdded = numberRows - numberRowsAtContinuous_;
          if (numberAdded) {
            int *added = new int[numberAdded];
            for (int i = 0; i < numberAdded; i++)
              added[i] = i + numberRowsAtContinuous_;
            solver_->deleteRows(numberAdded, added);
            delete[] added;
            // resolve so optimal
            resolve(solver_);
          }
        }
        OsiClpSolverInterface *clpSolver = dynamic_cast< OsiClpSolverInterface * >(solver_);
        if (clpSolver) {
          // Maybe solver might like to know only column bounds will change
          // int options = clpSolver->specialOptions();
          // clpSolver->setSpecialOptions(options|128);
          clpSolver->synchronizeModel();
        }
      } else {
        OsiClpSolverInterface *clpSolver = dynamic_cast< OsiClpSolverInterface * >(solver_);
        if (clpSolver) {
          // make sure factorization can't carry over
          int options = clpSolver->specialOptions();
          clpSolver->setSpecialOptions(options & (~8));
        }
      }
    }
  } else {
    OsiClpSolverInterface *clpSolver = dynamic_cast< OsiClpSolverInterface * >(solver_);
    if (clpSolver) {
      // Maybe solver might like to know only column bounds will change
      // int options = clpSolver->specialOptions();
      // clpSolver->setSpecialOptions(options|128);
      clpSolver->synchronizeModel();
    }
    if (numberCutGenerators_) {
      int i;
      // What if not feasible as cuts may have helped
      if (feasible) {
        for (i = 0; i < numberNewCuts_; i++) {
          int iGenerator = whichGenerator_[i];
#ifdef CONFLICT_CUTS
          assert(iGenerator >= 0);
#endif
          if (iGenerator >= 0)
            iGenerator = iGenerator % 10000;
          if (iGenerator >= 0 && iGenerator < numberCutGenerators_)
            generator_[iGenerator]->incrementNumberCutsActive();
        }
      }
    }
  }
}


// Generate one round of cuts - serial mode
int CbcModel::serialCuts(OsiCuts &theseCuts, CbcNode *node, OsiCuts &slackCuts,
  int lastNumberCuts)
{
  /*
      Adaptive root cut-generator skip (see setCutGeneratorAdaptiveSkip()):
      a generator that has been actually tried at least
      skip.minTries times at the root and produced no cut at all
      in the last skip.missThreshold consecutive tries is put on
      "backoff" -- skipped for skip.initialPeriod passes, then
      retried once; every further miss doubles the backoff period up to
      skip.maxPeriod (see CbcCutAdaptiveSkipSettings; the cbc CLI sets
      them from the cutSkip* parameters). A single hit at any point resets the streak
      and the backoff, so a generator that starts working again (e.g. once
      other cuts have tightened the relaxation) is never abandoned for
      good. Root-only, deterministic (based only on cut counts, never on
      wall-clock time). On by default for the `cbc` CLI as of 2026-09 (see
      CbcParam::MOREMOREMIPOPTIONS's default in CbcParameters.cpp); still
      opt-in for direct CbcModel API/library use (see
      setCutGeneratorAdaptiveSkip()).
    */
  const CbcCutAdaptiveSkipSettings &skip = cutAdaptiveSkipSettings_;
  // Never throttle on genuinely small problems: CbcSolver.cpp's own
  // configureCutGenerators() logic already treats getNumCols() below this
  // threshold as "cheap enough to always do up to 100 root passes"
  // (setMaximumCutPassesAtRoot(-100)), i.e. it deliberately keeps trying
  // every generator every pass regardless of recent productivity because
  // the LP re-optimization cost is negligible there. Our goal is to speed
  // up/de-risk the *hard*, expensive instances -- small ones already get
  // the "throw lots of cuts, it's cheap" treatment and gain nothing (and
  // risk a worse bound) from adaptive skip, so exempt them outright.
  const bool cutAdaptiveSkip = cutGeneratorAdaptiveSkip()
    && solver_->getNumCols() >= skip.minCols;
  /*
      Is it time to scan the cuts in order to remove redundant cuts? If so, set
      up to do it.
    */
  int fullScan = 0;
  if ((numberNodes_ % SCANCUTS) == 0 || (specialOptions_ & 256) != 0) {
    fullScan = 1;
    if (!numberNodes_ || (specialOptions_ & 256) != 0)
      fullScan = 2;
    specialOptions_ &= ~256; // mark as full scan done
  }
  int switchOff = (!doCutsNow(1) && !fullScan) ? 1 : 0;
  int status = 0;
  int i;
#ifdef CBC_LAGRANGEAN_SOLVERS
  OsiSolverInterface *baseLagrangeanSolver = nullptr;
  OsiSolverInterface *cleanLagrangeanSolver = nullptr;
#endif
  for (i = 0; i < numberCutGenerators_ && (!this->maximumSecondsReached()) && !eventHappened_;
    i++) {
    int numberRowCutsBefore = theseCuts.sizeRowCuts();
    int numberColumnCutsBefore = theseCuts.sizeColCuts();
    int numberRowCutsAfter = numberRowCutsBefore;
    int numberColumnCutsAfter = numberColumnCutsBefore;
    /*printf("GEN %d %s switches %d\n",
               i,generator_[i]->cutGeneratorName(),
               generator_[i]->switches());*/
    bool generate = generator_[i]->normal();
    // skip if not optimal and should be (maybe a cut generator has fixed
    // variables)
    if (generator_[i]->howOften() <= -100 || (generator_[i]->needsOptimalBasis() && !solver_->basisIsAvailable()) || generator_[i]->switchedOff())
      generate = false;
    if (switchOff && !generator_[i]->mustCallAgain()) {
      // switch off if default
      if (generator_[i]->howOften() == 1 && generator_[i]->whatDepth() < 0) {
        generate = false;
      } else if (currentDepth_ > -10 && switchOff == 2) {
        generate = false;
      }
    }
    if (generator_[i]->whetherCallAtEnd())
      generate = false;
    if (generate && !node && !parentModel_ && !numberNodes_
      && generator_[i]->rootCallPeriod() > 0
      && (currentPassNumber_ - 1) % generator_[i]->rootCallPeriod())
      generate = false;
    if (generate && !node && !parentModel_ && cutAdaptiveSkip
      && !generator_[i]->rootCallPeriod()) {
      // On backoff after repeated consecutive misses at root -- skip until
      // the scheduled retry pass (see bookkeeping below).
      const int nextRetry = generator_[i]->nextRetryPass();
      if (nextRetry > 0 && currentPassNumber_ < nextRetry) {
        generate = false;
        if (getenv("CBC_CUT_ADAPTIVE_SKIP_DEBUG"))
          fprintf(stderr, "[adaptive-skip] pass=%d generator=%s SKIPPED (retry at %d)\n",
            currentPassNumber_, generator_[i]->cutGeneratorName(), nextRetry);
      }
    }
    const OsiRowCutDebugger *debugger = nullptr;
    bool onOptimalPath = false;
    if (generate) {
      // Skip generator entirely if time has already expired.
      if (maximumSecondsReached()) {
        generate = false;
      }
    }
    if (generate) {
      // Wire CBC's remaining wall-clock budget into CglBKClique so its
      // O(n²) bitstring construction and BK recursion are bounded.
      {
        CglBKClique *bkClq = dynamic_cast< CglBKClique * >(generator_[i]->generator());
        if (bkClq) {
          const double maxSec = getMaximumSeconds();
          const double rem = (maxSec < 5.0e7) ? (maxSec - getCurrentSeconds()) : 0.0;
          bkClq->setMaxSeconds(rem > 0.0 ? rem : 0.0);
        }
      }
      // Wire CBC's remaining time into CglProbing so its bound-propagation
      // loop does not run past the global time limit.
      {
        CglProbing *probing = dynamic_cast< CglProbing * >(generator_[i]->generator());
        if (probing) {
          const double maxSec = getMaximumSeconds();
          const double rem = (maxSec < 5.0e7) ? (maxSec - getCurrentSeconds()) : 0.0;
          probing->setMaxSeconds(rem > 0.0 ? rem : 0.0);
        }
      }
      // Wire CBC's remaining time into CglZeroHalf.  Cgl012Cut (the actual
      // separation engine behind CglZeroHalf) already polls a wall-clock
      // deadline throughout its hot loops (checkTimeLimit()), but that
      // deadline is only armed when CglCutGenerator::maxSeconds_ is set to
      // a positive value - without this wiring it stays at its default of
      // 0.0, so the built-in polling never actually triggers and a single
      // call can run unbounded on large/degenerate models (observed as a
      // 900+ second hang on instance z26).
      {
        CglZeroHalf *zeroHalf = dynamic_cast< CglZeroHalf * >(generator_[i]->generator());
        if (zeroHalf) {
          const double maxSec = getMaximumSeconds();
          const double rem = (maxSec < 5.0e7) ? (maxSec - getCurrentSeconds()) : 0.0;
          zeroHalf->setMaxSeconds(rem > 0.0 ? rem : 0.0);
        }
      }
#ifdef CHECK_KNOWN_SOLUTION
      // Diagnostic: snapshot ALL general-integer columns' bounds immediately
      // before this generator's generateCuts() call, so we can catch ANY
      // generator that directly tightens solver_'s bounds on a
      // general-integer column (bypassing the OsiColCut mechanism entirely)
      // -- not just the one column (C5865) previously known to be affected.
      double *debugGenIntLoBefore = nullptr;
      double *debugGenIntUpBefore = nullptr;
      int debugNumColsForTrace = 0;
      if ((specialOptions_ & 1) != 0) {
        debugNumColsForTrace = solver_->getNumCols();
        debugGenIntLoBefore = new double[debugNumColsForTrace];
        debugGenIntUpBefore = new double[debugNumColsForTrace];
        const double *loNow = solver_->getColLower();
        const double *upNow = solver_->getColUpper();
        for (int jc = 0; jc < debugNumColsForTrace; jc++) {
          debugGenIntLoBefore[jc] = loNow[jc];
          debugGenIntUpBefore[jc] = upNow[jc];
        }
      }
#endif
      // Diagnostic timing: a single generator call is only bounded by the
      // remaining time budget for CglBKClique/CglProbing (wired above) --
      // every other generator has no internal time check at all, so one
      // slow call (large/degenerate model) can silently run well past the
      // global time limit before the *next* generator's maximumSecondsReached()
      // check even gets a chance to fire. Bracket every call so a long tail
      // is attributed to a specific generator/pass instead of looking like
      // a mysterious delay between the last logged cut-table row and the
      // final "Stopped" summary line (or an external watchdog kill with no
      // diagnosable cause at all, if the call never returns before that).
      // Print a "starting" marker too (logLevel>=2 only -- this fires on
      // every call, unlike the >5s "took" summary below) so that if a call
      // never returns at all (killed by an external watchdog while still
      // inside generateCuts()), the log still names which generator/pass was
      // running instead of ending silently at the previous line.
      if (messageHandler()->logLevel() >= 2) {
        printf("  Cut generator %s (pass %d) starting...\n",
          generator_[i]->cutGeneratorName(), currentPassNumber_);
        fflush(stdout);
      }
      double generateCutsStart = CoinWallclockTime();
#ifndef CBC_LAGRANGEAN_SOLVERS
      bool mustResolve = generator_[i]->generateCuts(theseCuts, fullScan, solver_, node);
#else
      bool mustResolve;
      if (currentPassNumber_ < 99999)
        mustResolve = generator_[i]->generateCuts(theseCuts, fullScan, solver_, node);
      else
        mustResolve = generator_[i]->generateCuts(theseCuts, fullScan, solver_, node,
          &baseLagrangeanSolver,
          &cleanLagrangeanSolver);
#endif
      {
        const double generateCutsElapsed = CoinWallclockTime() - generateCutsStart;
        if (messageHandler()->logLevel() >= 2 && generateCutsElapsed > 5.0) {
          printf("  Cut generator %s (pass %d) took %.2fs\n",
            generator_[i]->cutGeneratorName(), currentPassNumber_, generateCutsElapsed);
          fflush(stdout);
        }
      }
      numberRowCutsAfter = theseCuts.sizeRowCuts();
#ifdef CHECK_KNOWN_SOLUTION
      if ((specialOptions_ & 1) != 0 && debugGenIntLoBefore) {
        const double *loAfter = solver_->getColLower();
        const double *upAfter = solver_->getColUpper();
        for (int jc = 0; jc < debugNumColsForTrace; jc++) {
          bool wasBinary = (debugGenIntUpBefore[jc] - debugGenIntLoBefore[jc] <= 1.0 + 1.0e-8)
            && debugGenIntLoBefore[jc] >= -1.0e-8 && debugGenIntUpBefore[jc] <= 1.0 + 1.0e-8;
          if (wasBinary || !solver_->isInteger(jc))
            continue;
          if (loAfter[jc] != debugGenIntLoBefore[jc] || upAfter[jc] != debugGenIntUpBefore[jc]) {
            printf("[direct-bound-trace-all] generator %d (%s) DIRECTLY changed "
                   "GENERAL-INTEGER col %d (%s) bounds in generateCuts(): "
                   "lo %.10g->%.10g up %.10g->%.10g (pass %d)\n",
              i, generator_[i]->cutGeneratorName(), jc, solver_->getColName(jc).c_str(),
              debugGenIntLoBefore[jc], loAfter[jc], debugGenIntUpBefore[jc], upAfter[jc],
              currentPassNumber_);
          }
        }
        delete[] debugGenIntLoBefore;
        delete[] debugGenIntUpBefore;
      }
      // Before flagging anything below as an "invalid cut", first verify the
      // known/reference solution is still reachable from the CURRENT node,
      // i.e. that it satisfies every column's current bounds. If branching
      // has already fixed some other variable away from the known solution's
      // value, then LOCALLY-VALID cuts derived at this node are legitimately
      // allowed to exclude the known solution -- that's not a bug, it's
      // expected: we're simply off the optimal-path subtree already.
      // OsiRowCutDebugger::onOptimalPath() is supposed to detect exactly
      // this, but has been observed to return false unconditionally for the
      // *preprocessed* root solver (see the getRowCutDebuggerAlways() note
      // below), so it cannot be trusted here either. Compute it manually
      // instead, directly from the current solver's bounds.
      bool knownSolutionStillOnPath = true;
      if ((specialOptions_ & 1) != 0) {
        OsiRowCutDebugger *debuggerForPathCheck = solver_->getRowCutDebuggerAlways();
        if (debuggerForPathCheck) {
          const double *knownSolutionForPathCheck = debuggerForPathCheck->optimalSolution();
          const double *lo = solver_->getColLower();
          const double *up = solver_->getColUpper();
          for (int col = 0; col < solver_->getNumCols(); col++) {
            if (knownSolutionForPathCheck[col] < lo[col] - 1.0e-6 || knownSolutionForPathCheck[col] > up[col] + 1.0e-6) {
              knownSolutionStillOnPath = false;
              break;
            }
          }
        }
      }
      if ((specialOptions_ & 1) != 0 && numberRowCutsBefore < numberRowCutsAfter && knownSolutionStillOnPath) {
        // NOTE: getRowCutDebugger() itself calls onOptimalPath() and returns
        // NULL whenever that's false -- and onOptimalPath() has been observed
        // to return false unconditionally for the *preprocessed* root solver
        // (integerVariable_ appears unset on the debugger CbcModel re-attaches
        // post-preprocessing), which silently disables this whole class of
        // checks. Use getRowCutDebuggerAlways() (bypasses onOptimalPath(),
        // only requires the debugger to be `active()`) so we still catch
        // genuinely invalid cuts and can attribute them to a generator.
        OsiRowCutDebugger *debuggerNow = solver_->getRowCutDebuggerAlways();
        for (int k = numberRowCutsBefore; debuggerNow && k < numberRowCutsAfter; k++) {
          const OsiRowCut *thisCut = theseCuts.rowCutPtr(k);
          if (debuggerNow->invalidCut(*thisCut)) {
            printf("[pre-resolve check] Cut generator %d (%s) produced "
                   "invalid cut (%dth in this go, pass %d)\n",
              i, generator_[i]->cutGeneratorName(),
              k - numberRowCutsBefore, currentPassNumber_);
            const CoinPackedVector &row = thisCut->row();
            int n = row.getNumElements();
            const int *idx = row.getIndices();
            const double *els = row.getElements();
            const double *knownSol = debuggerNow->optimalSolution();
            double lhsAtKnown = 0.0;
            printf("[pre-resolve check]   cut lb=%.10g ub=%.10g nElements=%d\n",
              thisCut->lb(), thisCut->ub(), n);
            for (int jj = 0; jj < n; jj++) {
              lhsAtKnown += els[jj] * knownSol[idx[jj]];
              printf("[pre-resolve check]     col %d (%s) coef=%.10g knownVal=%.10g\n",
                idx[jj], solver_->getColName(idx[jj]).c_str(), els[jj], knownSol[idx[jj]]);
            }
            printf("[pre-resolve check]   LHS at known solution = %.10g (must be in [%.10g,%.10g])\n",
              lhsAtKnown, thisCut->lb(), thisCut->ub());
          }
        }
      }
      // Same idea but for COLUMN cuts (variable fixings): check whether any
      // newly generated OsiColCut would fix a variable to a value that
      // excludes the known reference solution -- this is what actually
      // explains onOptimalPath() flipping false (a wrong *fixing*, not a
      // wrong row cut) for this instance.
      if ((specialOptions_ & 1) != 0 && numberColumnCutsBefore < theseCuts.sizeColCuts() && knownSolutionStillOnPath) {
        int numberColumnCutsNow = theseCuts.sizeColCuts();
        OsiRowCutDebugger *debuggerNow2 = solver_->getRowCutDebuggerAlways();
        for (int k = numberColumnCutsBefore; debuggerNow2 && k < numberColumnCutsNow; k++) {
          const OsiColCut *thisColCut = theseCuts.colCutPtr(k);
          const double *knownSolution = debuggerNow2->optimalSolution();
          const CoinPackedVector &lbs = thisColCut->lbs();
          const CoinPackedVector &ubs = thisColCut->ubs();
          int nlb = lbs.getNumElements();
          const int *lbIdx = lbs.getIndices();
          const double *lbVal = lbs.getElements();
          for (int jj = 0; jj < nlb; jj++) {
            int col = lbIdx[jj];
            if (knownSolution[col] < lbVal[jj] - 1.0e-6) {
              printf("[pre-resolve check] Cut generator %d (%s) produced "
                     "invalid COLUMN cut (bad new LB) on col %d (%s): "
                     "known=%.6f new LB=%.6f (pass %d)\n",
                i, generator_[i]->cutGeneratorName(), col,
                solver_->getColName(col).c_str(), knownSolution[col],
                lbVal[jj], currentPassNumber_);
            }
          }
          int nub = ubs.getNumElements();
          const int *ubIdx = ubs.getIndices();
          const double *ubVal = ubs.getElements();
          for (int jj = 0; jj < nub; jj++) {
            int col = ubIdx[jj];
            if (knownSolution[col] > ubVal[jj] + 1.0e-6) {
              printf("[pre-resolve check] Cut generator %d (%s) produced "
                     "invalid COLUMN cut (bad new UB) on col %d (%s): "
                     "known=%.6f new UB=%.6f (pass %d)\n",
                i, generator_[i]->cutGeneratorName(), col,
                solver_->getColName(col).c_str(), knownSolution[col],
                ubVal[jj], currentPassNumber_);
            }
          }
        }
      }
#endif
      if (fullScan && generator_[i]->howOften() == 1000000 + SCANCUTS_PROBING) {
        CglProbing *probing = dynamic_cast< CglProbing * >(generator_[i]->generator());
        if (probing && (numberRowCutsBefore < numberRowCutsAfter || numberColumnCutsBefore < theseCuts.sizeColCuts())) {
          // switch on
          generator_[i]->setHowOften(1);
        }
      }
      if (numberRowCutsBefore < numberRowCutsAfter && generator_[i]->mustCallAgain() && status >= 0)
        /*printf("%s before %d after %d must %c atend %c off %c endmode %c\n",
                   generator_[i]->cutGeneratorName(),
                   numberRowCutsBefore,numberRowCutsAfter,
                   generator_[i]->mustCallAgain() ? 'Y': 'N',
                   generator_[i]->whetherCallAtEnd() ? 'Y': 'N',
                   generator_[i]->switchedOff() ? 'Y': 'N',
                   generator_[i]->whetherInMustCallAgainMode() ? 'Y': 'N');*/
        if (numberRowCutsBefore < numberRowCutsAfter && generator_[i]->mustCallAgain() && status >= 0)
          status = 1; // say must go round
      // Check last cut to see if infeasible
      /*
            The convention is that if the generator proves infeasibility, it
         should return as its last cut something with lb > ub.
            */
      if (numberRowCutsBefore < numberRowCutsAfter) {
        const OsiRowCut *thisCut = theseCuts.rowCutPtr(numberRowCutsAfter - 1);
        if (thisCut->lb() > thisCut->ub()) {
          status = -1; // sub-problem is infeasible
          break;
        }
      }
#ifdef CBC_DEBUG
      {
        int k;
        for (k = numberRowCutsBefore; k < numberRowCutsAfter; k++) {
          OsiRowCut thisCut = theseCuts.rowCut(k);
          /* check size of elements.
                       We can allow smaller but this helps debug generators as
             it is unsafe to have small elements */
          int n = thisCut.row().getNumElements();
          const int *column = thisCut.row().getIndices();
          const double *element = thisCut.row().getElements();
          // assert (n);
          for (int i = 0; i < n; i++) {
            double value = element[i];
            assert(fabs(value) > 1.0e-12 && fabs(value) < 1.0e20);
          }
        }
      }
#endif
      if (mustResolve /*|| (specialOptions_&1) != 0*/) {
        int returnCode = resolve(node ? node->nodeInfo() : nullptr, 2);
        if (returnCode == 0)
          status = -1;
        if (returnCode < 0 && !status)
          status = 2;
#ifdef CHECK_KNOWN_SOLUTION
        if ((specialOptions_ & 1) != 0) {
          debugger = solver_->getRowCutDebugger();
          if (debugger)
            onOptimalPath = (debugger->onOptimalPath(*solver_));
          else
            onOptimalPath = false;
          if (onOptimalPath && !solver_->isDualObjectiveLimitReached())
            assert(status >= 0);
        }
#endif
        if (status < 0)
          break;
      }
    }
    numberRowCutsAfter = theseCuts.sizeRowCuts();
    numberColumnCutsAfter = theseCuts.sizeColCuts();
    if (generate && !node && !parentModel_ && cutAdaptiveSkip
      && !generator_[i]->rootCallPeriod()) {
      bool producedCuts = (numberRowCutsAfter > numberRowCutsBefore) || (numberColumnCutsAfter > numberColumnCutsBefore);
      // For generators marked boundStallAware(), a pass where root progress
      // has been negligible (ineffectualCuts(), set just before this loop
      // from the last two passes' objectives -- see solveWithCuts()) still
      // counts as a miss even if the generator DID produce cuts: those cuts
      // are not moving the bound, so letting them keep resetting the
      // adaptive-skip backoff would defeat its purpose for exactly the
      // expensive/marginal generators it exists to throttle.
      if (producedCuts && generator_[i]->boundStallAware() && generator_[i]->ineffectualCuts())
        producedCuts = false;
      if (getenv("CBC_CUT_ADAPTIVE_SKIP_DEBUG"))
        fprintf(stderr, "[adaptive-skip] pass=%d generator=%s produced=%d misses-before=%d\n",
          currentPassNumber_, generator_[i]->cutGeneratorName(), (int)producedCuts,
          generator_[i]->numberConsecutiveMisses());
      if (producedCuts) {
        generator_[i]->setNumberConsecutiveMisses(0);
        generator_[i]->setNextRetryPass(0);
        generator_[i]->setRetryPeriod(0);
      } else {
        int misses = generator_[i]->numberConsecutiveMisses() + 1;
        generator_[i]->setNumberConsecutiveMisses(misses);
        if (currentPassNumber_ >= skip.minTries && misses >= skip.missThreshold) {
          int period = generator_[i]->retryPeriod();
          period = (period <= 0) ? skip.initialPeriod : CoinMin(period * 2, skip.maxPeriod);
          generator_[i]->setRetryPeriod(period);
          generator_[i]->setNextRetryPass(currentPassNumber_ + period);
          if (getenv("CBC_CUT_ADAPTIVE_SKIP_DEBUG"))
            fprintf(stderr, "[adaptive-skip] pass=%d generator=%s entering backoff "
                            "(misses=%d, retry at %d)\n",
              currentPassNumber_, generator_[i]->cutGeneratorName(), misses,
              currentPassNumber_ + period);
        }
      }
    }
#ifdef CHECK_KNOWN_SOLUTION
    if ((specialOptions_ & 1) != 0) {
      if (onOptimalPath) {
        int k;
        for (k = numberRowCutsBefore; k < numberRowCutsAfter; k++) {
          OsiRowCut thisCut = theseCuts.rowCut(k);
          if (debugger->invalidCut(thisCut)) {
            solver_->getRowCutDebuggerAlways()->printOptimalSolution(*solver_);
            solver_->writeMpsNative("badCut.mps", nullptr, nullptr, 2);
            printf("Cut generator %d (%s) produced invalid cut (%dth in this "
                   "go)\n",
              i, generator_[i]->cutGeneratorName(),
              k - numberRowCutsBefore);
            const double *lower = getColLower();
            const double *upper = getColUpper();
            int numberColumns = solver_->getNumCols();
            if (numberColumns < 200) {
              for (int i = 0; i < numberColumns; i++)
                printf("%d bounds %g,%g\n", i, lower[i], upper[i]);
            }
            abort();
          }
          assert(!debugger->invalidCut(thisCut));
        }
      }
    }
#endif
    /*
          The cut generator has done its thing, and maybe it generated some
          cuts.  Do a bit of bookkeeping: load
          whichGenerator[i] with the index of the generator responsible for a
       cut, and place cuts flagged as global in the global cut pool for the
       model.

          lastNumberCuts is the sum of cuts added in previous iterations; it's
       the offset to the proper starting position in whichGenerator.
        */
    int numberBefore = numberRowCutsBefore + lastNumberCuts;
    int numberAfter = numberRowCutsAfter + lastNumberCuts;
    // possibly extend whichGenerator
    resizeWhichGenerator(numberBefore, numberAfter);
    if (!numberRowCutsAfter && !numberColumnCutsAfter && (moreSpecialOptions2_ & 65536) != 0)
      break;
    int j;

    /*
          Look for numerically unacceptable cuts.
        */
    bool dodgyCuts = false;
    for (j = numberRowCutsBefore; j < numberRowCutsAfter; j++) {
      const OsiRowCut *thisCut = theseCuts.rowCutPtr(j);
      if (thisCut->lb() > 1.0e10 || thisCut->ub() < -1.0e10) {
        dodgyCuts = true;
        break;
      }
      whichGenerator_[numberBefore++] = i + 20000;
      if (!numberNodes_ || generator_[i]->globalCuts())
        whichGenerator_[numberBefore - 1] = i + 10000;
      if (thisCut->lb() > thisCut->ub())
        status = -1; // sub-problem is infeasible
      if (thisCut->globallyValid() || !numberNodes_) {
        // add to global list
        OsiRowCut newCut(*thisCut);
        newCut.setGloballyValid(true);
        newCut.mutableRow().setTestForDuplicateIndex(false);
        globalCuts_.addCutIfNotDuplicate(newCut);
        whichGenerator_[numberBefore - 1] = i + 10000;
      }
    }
    if (dodgyCuts) {
      for (int k = numberRowCutsAfter - 1; k >= j; k--) {
        const OsiRowCut *thisCut = theseCuts.rowCutPtr(k);
        if (thisCut->lb() > thisCut->ub())
          status = -1; // sub-problem is infeasible
        if (thisCut->lb() > 1.0e10 || thisCut->ub() < -1.0e10)
          theseCuts.eraseRowCut(k);
      }
      numberRowCutsAfter = theseCuts.sizeRowCuts();
      for (; j < numberRowCutsAfter; j++) {
        const OsiRowCut *thisCut = theseCuts.rowCutPtr(j);
        whichGenerator_[numberBefore++] = i + 20000;
        if (!numberNodes_ || generator_[i]->globalCuts())
          whichGenerator_[numberBefore - 1] = i + 10000;
        if (thisCut->globallyValid()) {
          // add to global list
          OsiRowCut newCut(*thisCut);
          newCut.setGloballyValid(true);
          newCut.mutableRow().setTestForDuplicateIndex(false);
          globalCuts_.addCutIfNotDuplicate(newCut);
          whichGenerator_[numberBefore - 1] = i + 10000;
        }
      }
    }
    for (j = numberColumnCutsBefore; j < numberColumnCutsAfter; j++) {
      // whichGenerator_[numberBefore++] = i ;
      const OsiColCut *thisCut = theseCuts.colCutPtr(j);
      if (thisCut->globallyValid()) {
        // fix
        makeGlobalCut(thisCut);
      }
    }
  }
  /*
      End of loop to run each cut generator.
    */
#ifdef CBC_LAGRANGEAN_SOLVERS
  delete baseLagrangeanSolver;
  delete cleanLagrangeanSolver;
#endif
  if (status >= 0) {
    // delete null cuts
    int nCuts = theseCuts.sizeRowCuts();
    int k;
    for (k = nCuts - 1; k >= 0; k--) {
      const OsiRowCut *thisCut = theseCuts.rowCutPtr(k);
      int n = thisCut->row().getNumElements();
      if (!n)
        theseCuts.eraseRowCut(k);
    }
  }
  // Add in any violated saved cuts
  if (!node && !parentModel_ && !numberNodes_
    && cutPoolFilterSettings_.rootReusePeriod > 0
    && currentPassNumber_ % cutPoolFilterSettings_.rootReusePeriod == 0
    && (theseCuts.sizeRowCuts() || theseCuts.sizeColCuts())) {
    double tolerance;
    solver_->getDblParam(OsiPrimalTolerance, tolerance);
    std::vector< std::pair< double, int > > candidates;
    for (int k = 0; k < slackCuts.sizeRowCuts(); ++k) {
      const OsiRowCut &cut = slackCuts.rowCut(k);
      double violation = cut.violated(cbcColSolution_);
      if (violation <= 100.0 * tolerance)
        continue;
      double norm = 0.0;
      for (int j = 0; j < cut.row().getNumElements(); ++j)
        norm = std::hypot(norm, cut.row().getElements()[j]);
      if (std::isfinite(norm) && norm > 0.0 && std::isfinite(violation))
        candidates.emplace_back(-violation / norm, k);
    }
    std::sort(candidates.begin(), candidates.end());
    int added = 0;
    int numberOld = theseCuts.sizeRowCuts() + lastNumberCuts;
    resizeWhichGenerator(numberOld, numberOld + std::min(
      static_cast< int >(candidates.size()), cutPoolFilterSettings_.rootReuseMaxCuts));
    for (const auto &candidate : candidates) {
      if (added >= cutPoolFilterSettings_.rootReuseMaxCuts)
        break;
      OsiRowCut cut = slackCuts.rowCut(candidate.second);
      if (theseCuts.insertIfNotDuplicate(cut)) {
        whichGenerator_[numberOld++] = 20097;
        ++added;
      }
    }
    if (handler_->logLevel() > 1)
      printf("[root-reuse] pass=%d pool=%d violated=%d added=%d period=%d cap=%d\n",
        currentPassNumber_, slackCuts.sizeRowCuts(),
        static_cast< int >(candidates.size()), added,
        cutPoolFilterSettings_.rootReusePeriod, cutPoolFilterSettings_.rootReuseMaxCuts);
  }
  if (!theseCuts.sizeRowCuts() && !theseCuts.sizeColCuts()) {
    int numberOld = theseCuts.sizeRowCuts() + lastNumberCuts;
    int numberCuts = slackCuts.sizeRowCuts();
    int i;
    // possibly extend whichGenerator
    resizeWhichGenerator(numberOld, numberOld + numberCuts);
    double primalTolerance;
    solver_->getDblParam(OsiPrimalTolerance, primalTolerance);
    for (i = 0; i < numberCuts; i++) {
      const OsiRowCut *thisCut = slackCuts.rowCutPtr(i);
      if (thisCut->violated(cbcColSolution_) > 100.0 * primalTolerance) {
        if (messageHandler()->logLevel() > 2)
          printf("Old cut added - violation %g\n",
            thisCut->violated(cbcColSolution_));
        whichGenerator_[numberOld++] = 20097;
        theseCuts.insert(*thisCut);
      }
    }
  }
  return status;
}

/*
  Remove slack cuts. We obtain a basis and scan it. Cuts with basic slacks
  are purged. If any cuts are purged, resolve() is called to restore the
  solution held in the solver.	If resolve() pivots, there's the possibility
  that a slack may be pivoted in (trust me :-), so the process iterates.
  Setting allowResolve to false will suppress reoptimisation (but see note
  below).

  At the level of the solver's constraint system, loose cuts are really
  deleted.  There's an implicit assumption that deleteRows will also update
  the active basis in the solver.

  At the level of nodes and models, it's more complicated.

  New cuts exist only in the collection of cuts passed as a parameter. They
  are deleted from the collection and that's the end of them.

  Older cuts have made it into addedCuts_. Two separate actions are needed.
  The reference count for the CbcCountRowCut object is decremented. If this
  count falls to 0, the node which owns the cut is located, the reference to
  the cut is removed, and then the cut object is destroyed (courtesy of the
  CbcCountRowCut destructor). We also need to set the addedCuts_ entry to
  NULL. This is important so that when it comes time to generate basis edits
  we can tell this cut was dropped from the basis during processing of the
  node.

  NOTE: In general, it's necessary to call resolve() after purging slack
        cuts.  Deleting constraints constitutes a change in the problem, and
        an OSI is not required to maintain a valid solution when the problem
        is changed. But ... it's really useful to maintain the active basis,
        and the OSI is supposed to do that. (Yes, it's splitting hairs.) In
        some places, it's possible to know that the solution will never be
        consulted after this call, only the basis.  (E.g., this routine is
        called as a last act before generating info to place the node in the
        live set.) For such use, set allowResolve to false.

  TODO: No real harm would be done if we just ignored the rare occasion when
        the call to resolve() pivoted a slack back into the basis. It's a
        minor inefficiency, at worst. But it does break assertions which
        check that there are no loose cuts in the basis. It might be better
        to remove the assertions.
*/

int CbcModel::takeOffCuts(OsiCuts &newCuts, bool allowResolve,
  OsiCuts *saveCuts, int numberNewCuts,
  const OsiRowCut **addedCuts)

{ // int resolveIterations = 0 ;
  if ((moreSpecialOptions2_ & 524288) != 0)
    return 0; // leaving all root cuts
  int numberDropped = 0;
  int firstOldCut = numberRowsAtContinuous_;
  int totalNumberCuts = numberNewCuts_ + numberOldActiveCuts_;
  assert(numberRowsAtContinuous_ + totalNumberCuts == solver_->getNumRows());
  int *solverCutIndices = new int[totalNumberCuts];
  int *newCutIndices = new int[numberNewCuts_];
  const CoinWarmStartBasis *ws;
  CoinWarmStartBasis::Status status;
  // #define CBC_HAS_CLP_KEEP_STATUS
#ifdef CBC_HAS_CLP_KEEP_STATUS
  int problemStatus = -1;
  OsiClpSolverInterface *clpSolver = dynamic_cast< OsiClpSolverInterface * >(solver_);
  if (clpSolver)
    problemStatus = clpSolver->getModelPtr()->status();
#endif
  bool needPurge = true;
  /*
      The outer loop allows repetition of purge in the event that reoptimisation
      changes the basis. To start an iteration, clear the deletion counts and
     grab the current basis.
    */
  while (needPurge) {
    int numberNewToDelete = 0;
    int numberOldToDelete = 0;
    int i;
    int kCut = 0;
    ws = dynamic_cast< const CoinWarmStartBasis * >(solver_->getWarmStart());
    /*
          Scan the basis entries of the old cuts generated prior to this round
       of cut generation.  Loose cuts are `removed' by decrementing their
       reference count and setting the addedCuts_ entry to NULL. (If the
       reference count falls to 0, they're really deleted.  See CbcModel and
       CbcCountRowCut doc'n for principles of cut handling.)
        */
    int oldCutIndex = 0;
    if (numberOldActiveCuts_) {
      lockThread();
      for (i = 0; i < numberOldActiveCuts_; i++) {
        status = ws->getArtifStatus(i + firstOldCut);
        while (!addedCuts_[oldCutIndex])
          oldCutIndex++;
        assert(oldCutIndex < currentNumberCuts_);
        // always leave if from nextRowCut_
        if (status == CoinWarmStartBasis::basic && (addedCuts_[oldCutIndex]->effectiveness() <= 1.0e10 || addedCuts_[oldCutIndex]->canDropCut(solver_, i + firstOldCut))) {
          solverCutIndices[numberOldToDelete++] = i + firstOldCut;
          if (saveCuts) {
            // send to cut pool
            OsiRowCut *slackCut = addedCuts_[oldCutIndex];
            if (slackCut->effectiveness() != -1.234) {
              slackCut->setEffectiveness(-1.234);
              slackCut->setGloballyValid();
              saveCuts->insert(*slackCut);
            }
          }
          if (addedCuts_[oldCutIndex]->decrement() == 0)
            delete addedCuts_[oldCutIndex];
          addedCuts_[oldCutIndex] = nullptr;
          oldCutIndex++;
        } else {
          int iGenerator = addedCuts_[oldCutIndex]->whichCutGenerator();
          if (iGenerator == -1)
            iGenerator = 100;
          whichGenerator_[kCut++] = iGenerator;
          oldCutIndex++;
        }
      }
      unlockThread();
    }
    /*
          Scan the basis entries of the new cuts generated with this round of
       cut generation.  At this point, newCuts is the only record of the new
       cuts, so when we delete loose cuts from newCuts, they're really gone.
       newCuts is a vector, so it's most efficient to compress it (eraseRowCut)
       from back to front.
        */
    int firstNewCut = firstOldCut + numberOldActiveCuts_;
    int nCuts = newCuts.sizeRowCuts();
    for (i = 0; i < nCuts; i++) {
      status = ws->getArtifStatus(i + firstNewCut);
      if (status == CoinWarmStartBasis::basic &&
        /*whichGenerator_[i]!=-2*/ newCuts.rowCutPtr(i)->effectiveness() < 1.0e20) {
        solverCutIndices[numberNewToDelete + numberOldToDelete] = i + firstNewCut;
        newCutIndices[numberNewToDelete++] = i;
      } else { // save which generator did it
        // 20098 means branch cut! assert (whichGenerator_[i]!=20098); // ??
        // what if it is - memory leak?
        whichGenerator_[kCut++] = whichGenerator_[i];
      }
    }
    int baseRow = firstNewCut + nCuts;
    // OsiRowCut ** mutableAdded = const_cast<OsiRowCut **>(addedCuts);
    int numberTotalToDelete = numberNewToDelete + numberOldToDelete;
    for (i = 0; i < numberNewCuts; i++) {
      status = ws->getArtifStatus(i + baseRow);
      if (status != CoinWarmStartBasis::basic ||
        /*whichGenerator_[i+nCuts]==-2*/ addedCuts[i]->effectiveness() >= 1.0e20) {
        newCuts.insert(*addedCuts[i]);
        // newCuts.insert(mutableAdded[i]) ;
        // mutableAdded[i]=NULL;
        // if (status == CoinWarmStartBasis::basic&&whichGenerator_[i]!=-2) {
        // save which generator did it
        // whichGenerator_[k++] = whichGenerator_[i+nCuts] ;
        //}
      } else {
        solverCutIndices[numberTotalToDelete++] = i + baseRow;
      }
    }
    numberNewCuts = 0;
    numberNewCuts_ = newCuts.sizeRowCuts();
    delete ws;
    for (i = numberNewToDelete - 1; i >= 0; i--) {
      int iCut = newCutIndices[i];
      if (saveCuts) {
        // send to cut pool
        OsiRowCut *slackCut = newCuts.rowCutPtrAndZap(iCut);
        if (slackCut->effectiveness() != -1.234) {
          slackCut->setEffectiveness(-1.234);
          slackCut->setGloballyValid();
          saveCuts->insert(slackCut);
        } else {
          delete slackCut;
        }
      } else {
        newCuts.eraseRowCut(iCut);
      }
    }
    /*
          Did we delete anything? If so, delete the cuts from the constraint
       system held in the solver and reoptimise unless we're forbidden to do so.
       If the call to resolve() results in pivots, there's the possibility we
       again have basic slacks. Repeat the purging loop.
        */
    if (numberTotalToDelete > 0) {
      solver_->deleteRows(numberTotalToDelete, solverCutIndices);
      numberDropped += numberTotalToDelete;
      numberNewCuts_ -= numberNewToDelete;
      assert(numberNewCuts_ == newCuts.sizeRowCuts());
      numberOldActiveCuts_ -= numberOldToDelete;
#ifdef CBC_DEBUG
      printf("takeOffCuts: purged %d+%d cuts\n", numberOldToDelete,
        numberNewToDelete);
#endif
      if (allowResolve) {
        phase_ = 3;
        // can do quick optimality check
        int easy = 2;
        solver_->setHintParam(OsiDoInBranchAndCut, true, OsiHintDo, &easy);
        resolve(solver_);
        setPointers(solver_);
        solver_->setHintParam(OsiDoInBranchAndCut, true, OsiHintDo, nullptr);
        if (solver_->getIterationCount() == 0) {
          needPurge = false;
        }
#ifdef CBC_DEBUG
        else {
          printf("Repeating purging loop. %d iters.\n",
            solver_->getIterationCount());
        }
#endif
      } else {
        needPurge = false;
      }
    } else {
      needPurge = false;
    }
  }

#ifdef CBC_HAS_CLP_KEEP_STATUS
  // need to check further that only zero duals dropped
  if (clpSolver) // status may have got to -1
    clpSolver->getModelPtr()->setProblemStatus(problemStatus);
#endif
  /*
      Clean up and return.
    */
  delete[] solverCutIndices;
  delete[] newCutIndices;
  return numberDropped;
}
/*
  Detect a resolve that was cut short specifically because it hit the
  remaining-time deadline (Clp status==3, secondaryStatus==9 -- see
  ClpModel::onStopped()), as opposed to a genuine iteration-limit stop.
  OsiClpSolverInterface::isIterationLimitReached() deliberately excludes
  this case, and isAbandoned() does not cover it either, so a time-abandoned
  resolve would otherwise fall through as plain "infeasible" here and risk
  being mistaken for a proven-infeasible node/branch rather than an
  inconclusive one caused by running out of time.
*/
static bool resolveHitTimeLimit(const OsiSolverInterface *solver)
{
  const OsiClpSolverInterface *clpSolver = dynamic_cast< const OsiClpSolverInterface * >(solver);
  if (!clpSolver)
    return false;
  const ClpSimplex *clpSimplex = clpSolver->getModelPtr();
  return (clpSimplex->status() == 3 && clpSimplex->secondaryStatus() == 9);
}
/*
  Return values:
    1:	feasible
    0:	infeasible
   -1:	feasible and finished (do no more work on this subproblem)
*/
int CbcModel::resolve(CbcNodeInfo *parent, int whereFrom, double *saveSolution,
  double *saveLower, double *saveUpper)
{
#ifdef CBC_STATISTICS
  void cbc_resolve_check(const OsiSolverInterface *solver);
  cbc_resolve_check(solver_);
#endif
#ifdef CHECK_KNOWN_SOLUTION
  bool onOptimalPath = false;
  if ((specialOptions_ & 1) != 0) {
    // Diagnostic: pinpoint exactly which integer column's bounds first
    // exclude the known/reference solution (i.e. the first resolve() call
    // where the debugger transitions from valid to invalid), so we can
    // trace the transition back to whatever code path tightened it --
    // cut application, direct bound-fixing, heuristics, etc. -- rather than
    // just observing that it eventually happens.
    static bool s_wasOnOptimalPathTrace = true;
    OsiRowCutDebugger *debuggerTrace = solver_->getRowCutDebuggerAlways();
    if (debuggerTrace) {
      bool nowOnPath = debuggerTrace->onOptimalPath(*solver_);
      if (s_wasOnOptimalPathTrace && !nowOnPath) {
        const double *knownSolTrace = debuggerTrace->optimalSolution();
        const double *loTrace = solver_->getColLower();
        const double *upTrace = solver_->getColUpper();
        printf("[onpath-trace] known solution went OFF PATH at this resolve() "
               "call (pass=%d, node=%d)\n",
          currentPassNumber_, numberNodes_ + numberExtraNodes_);
        // Print the parent-chain depth and pointer addresses to confirm
        // whether this resolve() is really a descendant of the previously
        // "on path" node, or an unrelated node from a different subtree
        // visited next by best-first search (node numbering is a visitation
        // counter, NOT a parent/child index -- consecutive numbers can be
        // completely unrelated nodes).
        {
          int chainLen = 0;
          CbcNodeInfo *p = parent;
          printf("[onpath-trace]   parent chain:");
          while (p && chainLen < 40) {
            printf(" %p", (void *)p);
            p = p->parent();
            chainLen++;
          }
          printf(" (len=%d)\n", chainLen);
        }
        for (int jc = 0; jc < solver_->getNumCols(); jc++) {
          if (solver_->isInteger(jc)) {
            double v = knownSolTrace[jc];
            if (v > upTrace[jc] + 1.0e-3 || v < loTrace[jc] - 1.0e-3) {
              printf("[onpath-trace]   col %d (%s) known=%.10g lo=%.10g up=%.10g\n",
                jc, solver_->getColName(jc).c_str(), v, loTrace[jc], upTrace[jc]);
            }
          }
        }
      }
      s_wasOnOptimalPathTrace = nowOnPath;
    }
    const OsiRowCutDebugger *debugger = solver_->getRowCutDebugger();
    if (debugger) {
      onOptimalPath = true;
      printf("On optimal path d\n");
      solver_->writeMpsNative("onopt.mps", nullptr, nullptr, 2);
      // but check cuts
      OsiSolverInterface *temp = solver_->clone();
      const double *solution = debugger->optimalSolution();
      const double *lower = temp->getColLower();
      const double *upper = temp->getColUpper();
      int numberColumns = temp->getNumCols();
      int numberRows = temp->getNumRows();
      int n = continuousSolver_->getNumRows();
      const CoinPackedMatrix *rowCopy = temp->getMatrixByRow();
      const int *column = rowCopy->getIndices();
      const int *rowLength = rowCopy->getVectorLengths();
      const CoinBigIndex *rowStart = rowCopy->getVectorStarts();
      const double *rowLower = temp->getRowLower();
      const double *rowUpper = temp->getRowUpper();
      const double *element = rowCopy->getElements();
      for (int i = n; i < numberRows; i++) {
        double sum = 0.0;
        for (CoinBigIndex j = rowStart[i]; j < rowStart[i] + rowLength[i]; j++) {
          int iColumn = column[j];
          sum += element[j] * solution[iColumn];
        }
        if (sum < rowLower[i] - 1.0e-6 || sum > rowUpper[i] + 1.0e-6)
          printf("bad row %d %.10g <= %.10g <= %.10g\n",
            i, rowLower[i], sum, rowUpper[i]);
      }
      for (int i = 0; i < numberColumns; i++) {
        if (temp->isInteger(i)) {
          double value = floor(solution[i] + 0.5);
          assert(value >= lower[i] && value <= upper[i]);
          assert(fabs(value - solution[i]) < 1.0e-5);
          temp->setColLower(i, value);
          temp->setColUpper(i, value);
        }
      }
      temp->writeMpsNative("onopt2.mps", nullptr, nullptr, 2);
      temp->resolve();
      assert(temp->isProvenOptimal());
      delete temp;
    }
  }
#endif
  // We may have deliberately added in violated cuts - check to avoid message
  int iRow;
  int numberRows = solver_->getNumRows();
  const double *rowLower = solver_->getRowLower();
  const double *rowUpper = solver_->getRowUpper();
  bool feasible = true;
  for (iRow = numberRowsAtContinuous_; iRow < numberRows; iRow++) {
    if (rowLower[iRow] > rowUpper[iRow] + 1.0e-8)
      feasible = false;
  }
  // Can't happen if strong branching as would have been found before
  if ((!numberStrong_ || (moreSpecialOptions_ & 1073741824) != 0) && numberObjects_ > numberIntegers_) {
    int iColumn;
    int numberColumns = solver_->getNumCols();
    const double *columnLower = solver_->getColLower();
    const double *columnUpper = solver_->getColUpper();
    for (iColumn = 0; iColumn < numberColumns; iColumn++) {
      if (columnLower[iColumn] > columnUpper[iColumn] + 1.0e-5)
        feasible = false;
    }
  }
  OsiClpSolverInterface *clpSolver = dynamic_cast< OsiClpSolverInterface * >(solver_);
  /*
      Reoptimize. Consider the possibility that we should fathom on bounds. But
     be careful --- where the objective takes on integral values, we may want to
     keep a solution where the objective is right on the cutoff.
    */
  if (feasible) {
    int nTightened = 0;
    // Pierre pointed out that this is not valid for all solvers
    // so just do if Clp
#ifdef CHECK_KNOWN_SOLUTION
    if ((specialOptions_ & 1) != 0 && onOptimalPath) {
      solver_->writeMpsNative("before-tighten.mps", nullptr, nullptr, 2);
    }
#endif
    if (clpSolver && (!currentNode_ || (currentNode_->depth() & 2) != 0) && !solverCharacteristics_->solutionAddsCuts() && (moreSpecialOptions_ & 1073741824) == 0 && (moreSpecialOptions2_ & 65536) == 0) {
#ifdef CBC_HAS_NAUTY
      double *saveLower = nullptr;
      double *saveUpper = nullptr;
      if (getMaximumNodes() > 1000000 && (moreSpecialOptions2_ & 131072) != 0) {
        if (getMaximumNodes() - 1000000 < numberNodes_) {
          printf("switching off after %d nodes\n", numberNodes_);
          moreSpecialOptions2_ &= ~131072;
        }
      }
#define ORBIT_OLD_WAY 1
      if (rootSymmetryInfo_ && (moreSpecialOptions2_ & 131072) != 0) {
        int numberColumns = solver_->getNumCols();
        if (numberNodes_ && ORBIT_OLD_WAY) {
          saveLower = CoinCopyOfArray(solver_->getColLower(), numberColumns);
          saveUpper = CoinCopyOfArray(solver_->getColUpper(), numberColumns);
        } else {
          saveLower = CoinCopyOfArray(continuousSolver_->getColLower(), numberColumns);
          saveUpper = CoinCopyOfArray(continuousSolver_->getColUpper(), numberColumns);
        }
      }
#endif
#ifdef GET_ALL_SOLUTIONS
      if (dblParam_[CbcCutoffIncrement] != -3333.0)
        nTightened = clpSolver->tightenBounds();
#else
      nTightened = clpSolver->tightenBounds();
#endif
#ifdef CBC_HAS_NAUTY
      if (rootSymmetryInfo_ && (moreSpecialOptions2_ & 131072) != 0) {
        // better to sort changed for least interaction?
        if (nTightened || true) {
          int numberColumns = solver_->getNumCols();
          const double *upper = solver_->getColUpper();
          const double *lower = solver_->getColLower();
          int nExtra = 0;
          for (int iColumn = 0; iColumn < numberColumns; iColumn++) {
            if (!upper[iColumn] && saveUpper[iColumn] && !lower[iColumn])
              nExtra += rootSymmetryInfo_->changeBounds(
                iColumn, saveLower, saveUpper, solver_, ORBIT_OLD_WAY - 1);
          }
          if (nExtra) {
            rootSymmetryInfo_->fixSuccess(nExtra);
#ifdef CHECK_KNOWN_SOLUTION
            if ((specialOptions_ & 1) != 0 && onOptimalPath) {
              const OsiRowCutDebugger *debugger = solver_->getRowCutDebugger();
              if (!debugger) {
                // tighten did something???
                solver_->getRowCutDebuggerAlways()->printOptimalSolution(
                  *solver_);
                solver_->writeMpsNative("infeas4.mps", nullptr, nullptr, 2);
                printf("Not on optimalpath orbital tighten\n");
                // abort();
                onOptimalPath = false;
              }
            }
#endif
          }
        }
        delete[] saveLower;
        delete[] saveUpper;
      }
#endif
    }
    if (nTightened) {
      // printf("%d bounds tightened\n",nTightened);
#ifdef CHECK_KNOWN_SOLUTION
      if ((specialOptions_ & 1) != 0 && onOptimalPath) {
        const OsiRowCutDebugger *debugger = solver_->getRowCutDebugger();
        if (!debugger) {
          // tighten did something???
          solver_->getRowCutDebuggerAlways()->printOptimalSolution(*solver_);
          solver_->writeMpsNative("infeas4.mps", nullptr, nullptr, 2);
          printf("Not on optimalpath aaaa\n");
          // abort();
          onOptimalPath = false;
        }
      }
#endif
    }
    if (nTightened >= 0) {
      int nFix = resolve(solver_);
      numberIterations_ += solver_->getIterationCount();
      feasible = (solver_->isProvenOptimal() && !solver_->isDualObjectiveLimitReached());
      if (feasible) {
        // double check
        double testValue = solver_->getObjSenseInCbc() * solver_->getObjValue();
        // double cutoff = getCutoff();
        if (bestObjective_ - getCutoffIncrement() < testValue) {
#if CBC_USEFUL_PRINTING > 1
          double value;
          solver_->getDblParam(OsiDualObjectiveLimit, value);
          printf("Should cutoff as obj %.18g, best %.18g, inc %.18g - solver "
                 "cutoff %.18g model cutoff %.18g\n",
            testValue, bestObjective_, getCutoffIncrement(), value,
            getCutoff());
#endif
          feasible = false;
        }
      } else if (solver_->isAbandoned() || resolveHitTimeLimit(solver_)) {
        if (nFix != -1)
          setMaximumSeconds(-COIN_DBL_MAX);
        else
          feasible = false;
      }
#ifdef CHECK_KNOWN_SOLUTION
      if ((specialOptions_ & 1) != 0 && onOptimalPath) {
        if (!solver_->getRowCutDebugger()) {
          // tighten did something???
          solver_->getRowCutDebuggerAlways()->printOptimalSolution(*solver_);
          solver_->writeMpsNative("infeas4.mps", nullptr, nullptr, 2);
          // assert (solver_->getRowCutDebugger()) ;
          printf("Not on optimalpath e\n");
          // abort();
        }
      }
#endif
    } else {
      feasible = false;
    }
  }
  if (0 && feasible) {
    const double *lb = solver_->getColLower();
    const double *ub = solver_->getColUpper();
    const double *x = solver_->getColSolution();
    const double *dj = solver_->getReducedCost();
    int numberColumns = solver_->getNumCols();
    for (int i = 0; i < numberColumns; i++) {
      if (dj[i] > 1.0e-4 && ub[i] - lb[i] > 1.0e-4 && x[i] > lb[i] + 1.0e-4)
        printf("error %d %g %g %g %g\n", i, dj[i], lb[i], x[i], ub[i]);
      if (dj[i] < -1.0e-4 && ub[i] - lb[i] > 1.0e-4 && x[i] < ub[i] - 1.0e-4)
        printf("error %d %g %g %g %g\n", i, dj[i], lb[i], x[i], ub[i]);
    }
  }
  if (false && !feasible && continuousObjective_ < -1.0e30) {
    // at root node - double double check
    bool saveTakeHint;
    OsiHintStrength saveStrength;
    solver_->getHintParam(OsiDoDualInResolve, saveTakeHint, saveStrength);
    if (saveTakeHint || saveStrength == OsiHintIgnore) {
      solver_->setHintParam(OsiDoDualInResolve, false, OsiHintDo);
      resolve(solver_);
      solver_->setHintParam(OsiDoDualInResolve, saveTakeHint, saveStrength);
      numberIterations_ += solver_->getIterationCount();
      feasible = solver_->isProvenOptimal();
      //      solver_->writeMps("infeas");
    }
  }

  setPointers(solver_);
  if (feasible && saveSolution) {
    // called from CbcNode
    assert(saveLower);
    assert(saveUpper);
    int numberColumns = solver_->getNumCols();
    memcpy(saveSolution, solver_->getColSolution(),
      numberColumns * sizeof(double));
    reserveCurrentSolution(saveSolution);
    memcpy(saveLower, solver_->getColLower(), numberColumns * sizeof(double));
    memcpy(saveUpper, solver_->getColUpper(), numberColumns * sizeof(double));
  }
  if (clpSolver && !feasible) {
    // make sure marked infeasible -- but never stomp on a resolve that was
    // merely cut short by the remaining-time deadline (or abandoned for
    // numerical reasons) with a false proven-infeasible status; doing so
    // would erase the only signal (Clp status==3) that lets callers tell
    // "ran out of time" apart from "genuinely infeasible". See
    // resolveHitTimeLimit().
    if (!clpSolver->isProvenDualInfeasible() && !solver_->isAbandoned()
      && !resolveHitTimeLimit(solver_))
      clpSolver->getModelPtr()->setProblemStatus(1);
  }
  int returnStatus = feasible ? 1 : 0;
  if (strategy_) {
    /*
          Possible returns from status:
            -1:	no recommendation
             0: treat as optimal
             1: treat as optimal and finished (no more resolves, cuts, etc.)
             2: treat as infeasible.
        */
    // user can play clever tricks here
    int status = strategy_->status(this, parent, whereFrom);
    if (status >= 0) {
      if (status == 0)
        returnStatus = 1;
      else if (status == 1)
        returnStatus = -1;
      else
        returnStatus = 0;
    }
  }
  return returnStatus;
}

/* Set up objects.  Only do ones whose length is in range.
   If makeEquality true then a new model may be returned if
   modifications had to be made, otherwise "this" is returned.

   Could use Probing at continuous to extend objects
*/
CbcModel *CbcModel::findCliques(bool makeEquality, int atLeastThisMany,
  int lessThanThis, int /*defaultValue*/)
{
  // No objects are allowed to exist
  assert(numberObjects_ == numberIntegers_ || !numberObjects_);
  CoinPackedMatrix matrixByRow(*solver_->getMatrixByRow());
  int numberRows = solver_->getNumRows();
  int numberColumns = solver_->getNumCols();

  // We may want to add columns
  int numberSlacks = 0;
  int *rows = new int[numberRows];
  double *element = new double[numberRows];

  int iRow;

  findIntegers(true);
  numberObjects_ = numberIntegers_;

  int numberCliques = 0;
  OsiObject **object = new OsiObject *[numberRows];
  int *which = new int[numberIntegers_];
  char *type = new char[numberIntegers_];
  int *lookup = new int[numberColumns];
  int i;
  for (i = 0; i < numberColumns; i++)
    lookup[i] = -1;
  for (i = 0; i < numberIntegers_; i++)
    lookup[integerVariable_[i]] = i;

  // Statistics
#if COIN_DEVELOP > 1
  int totalP1 = 0, totalM1 = 0;
  int numberBig = 0, totalBig = 0;
  int numberFixed = 0;
#endif

  // Row copy
  const double *elementByRow = matrixByRow.getElements();
  const int *column = matrixByRow.getIndices();
  const CoinBigIndex *rowStart = matrixByRow.getVectorStarts();
  const int *rowLength = matrixByRow.getVectorLengths();

  // Column lengths for slacks
  const int *columnLength = solver_->getMatrixByCol()->getVectorLengths();

  const double *lower = getColLower();
  const double *upper = getColUpper();
  const double *rowLower = getRowLower();
  const double *rowUpper = getRowUpper();
  /*
      Scan the rows, looking for individual rows that are clique constraints.
    */

  for (iRow = 0; iRow < numberRows; iRow++) {
    int numberP1 = 0, numberM1 = 0;
    CoinBigIndex j;
    double upperValue = rowUpper[iRow];
    double lowerValue = rowLower[iRow];
    bool good = true;
    int slack = -1;
    /*
          Does this row qualify? All variables must be binary and all
       coefficients
          +/- 1.0. Variables with positive coefficients are recorded at the low
       end of which, variables with negative coefficients the high end.
        */
    for (j = rowStart[iRow]; j < rowStart[iRow] + rowLength[iRow]; j++) {
      int iColumn = column[j];
      int iInteger = lookup[iColumn];
      if (upper[iColumn] - lower[iColumn] < 1.0e-8) {
        // fixed
        upperValue -= lower[iColumn] * elementByRow[j];
        lowerValue -= lower[iColumn] * elementByRow[j];
        continue;
      } else if (upper[iColumn] != 1.0 || lower[iColumn] != 0.0) {
        good = false;
        break;
      } else if (iInteger < 0) {
        good = false;
        break;
      } else {
        if (columnLength[iColumn] == 1)
          slack = iInteger;
      }
      if (fabs(elementByRow[j]) != 1.0) {
        good = false;
        break;
      } else if (elementByRow[j] > 0.0) {
        which[numberP1++] = iInteger;
      } else {
        numberM1++;
        which[numberIntegers_ - numberM1] = iInteger;
      }
    }
    int iUpper = static_cast< int >(floor(upperValue + 1.0e-5));
    int iLower = static_cast< int >(ceil(lowerValue - 1.0e-5));
    /*
          What do we have? If the row upper bound is greater than 1-numberM1,
       this isn't a clique. If the row upper bound is 1-numberM1, we have the
       classic clique (an SOS1 on binary variables, if numberM1 = 0). If the
       upper bound equals numberM1, we can fix all variables. If the upper bound
       is less than numberM1, we're infeasible.

          A similar analysis applies using numberP1 against the lower bound.
        */
    int state = 0;
    if (upperValue < 1.0e6) {
      if (iUpper == 1 - numberM1)
        state = 1;
      else if (iUpper == -numberM1)
        state = 2;
      else if (iUpper < -numberM1)
        state = 3;
    }
    if (!state && lowerValue > -1.0e6) {
      if (-iLower == 1 - numberP1)
        state = -1;
      else if (-iLower == -numberP1)
        state = -2;
      else if (-iLower < -numberP1)
        state = -3;
    }
    /*
        What to do? If we learned nothing, move on to the next iteration. If
       we're infeasible, we're outta here. If we decided we can fix variables,
       do it.
        */
    if (good && state) {
      if (abs(state) == 3) {
        // infeasible
        numberObjects_ = -1;
        break;
      } else if (abs(state) == 2) {
        // we can fix all
#if COIN_DEVELOP > 1
        numberFixed += numberP1 + numberM1;
#endif
        if (state > 0) {
          // fix all +1 at 0, -1 at 1
          for (i = 0; i < numberP1; i++)
            solver_->setColUpper(integerVariable_[which[i]], 0.0);
          for (i = 0; i < numberM1; i++)
            solver_->setColLower(
              integerVariable_[which[numberIntegers_ - i - 1]], 1.0);
        } else {
          // fix all +1 at 1, -1 at 0
          for (i = 0; i < numberP1; i++)
            solver_->setColLower(integerVariable_[which[i]], 1.0);
          for (i = 0; i < numberM1; i++)
            solver_->setColUpper(
              integerVariable_[which[numberIntegers_ - i - 1]], 0.0);
        }
      } else {
        /*
                  And the final case: we have a clique constraint. If it's
           within the allowed size range, make a clique object.
                */
        int length = numberP1 + numberM1;
        if (length >= atLeastThisMany && length < lessThanThis) {
          // create object
          bool addOne = false;
          int objectType;
          /*
                      Choose equality (type 1) or inequality (type 0). If we're
             forcing equalities, add a slack.
                    */
          if (iLower == iUpper) {
            objectType = 1;
          } else {
            if (makeEquality) {
              objectType = 1;
              element[numberSlacks] = state;
              rows[numberSlacks++] = iRow;
              addOne = true;
            } else {
              objectType = 0;
            }
          }
          /*
                      Record the strong values for the variables. Variables with
             positive coefficients force all others when set to 1; variables
             with negative coefficients force when set to 0. If the clique is
             formed against the row lower bound, convert to the canonical form
             of a clique against the row upper bound.
                    */
          if (state > 0) {
#if COIN_DEVELOP > 1
            totalP1 += numberP1;
            totalM1 += numberM1;
#endif
            for (i = 0; i < numberP1; i++)
              type[i] = 1;
            for (i = 0; i < numberM1; i++) {
              which[numberP1] = which[numberIntegers_ - i - 1];
              type[numberP1++] = 0;
            }
          } else {
#if COIN_DEVELOP > 1
            totalP1 += numberM1;
            totalM1 += numberP1;
#endif
            for (i = 0; i < numberP1; i++)
              type[i] = 0;
            for (i = 0; i < numberM1; i++) {
              which[numberP1] = which[numberIntegers_ - i - 1];
              type[numberP1++] = 1;
            }
          }
          if (addOne) {
            // add in slack
            which[numberP1] = numberIntegers_ + numberSlacks - 1;
            slack = numberP1;
            type[numberP1++] = 1;
          } else if (slack >= 0) {
            for (i = 0; i < numberP1; i++) {
              if (which[i] == slack) {
                slack = i;
              }
            }
          }
          object[numberCliques] = new CbcClique(this, objectType, numberP1, which, type,
            1000000 + numberCliques, slack);
          numberCliques++;
        } else if (numberP1 + numberM1 >= lessThanThis) {
          // too big
#if COIN_DEVELOP > 1
          numberBig++;
          totalBig += numberP1 + numberM1;
#endif
        }
      }
    }
  }
  delete[] which;
  delete[] type;
  delete[] lookup;
#if COIN_DEVELOP > 1
  if (numberCliques < 0) {
    printf("*** Problem infeasible\n");
  } else {
    if (numberCliques)
      printf("%d cliques of average size %g found, %d P1, %d M1\n",
        numberCliques,
        (static_cast< double >(totalP1 + totalM1)) / (static_cast< double >(numberCliques)),
        totalP1, totalM1);
    else
      printf("No cliques found\n");
    if (numberBig)
      printf("%d large cliques ( >= %d) found, total %d\n", numberBig,
        lessThanThis, totalBig);
    if (numberFixed)
      printf("%d variables fixed\n", numberFixed);
  }
#endif
  /*
      If required, augment the constraint matrix with clique slacks. Seems like
     we should be able to add the necessary integer objects without a complete
      rebuild of existing integer objects, but I'd need to look further to
     confirm that (lh, 071219). Finally, add the clique objects.
    */
  if (numberCliques > 0 && numberSlacks && makeEquality) {
    COIN_DETAIL_PRINT(printf("adding %d integer slacks\n", numberSlacks));
    // add variables to make equality rows
    int *temp = new int[numberIntegers_ + numberSlacks];
    memcpy(temp, integerVariable_, numberIntegers_ * sizeof(int));
    // Get new model
    CbcModel *newModel = new CbcModel(*this);
    OsiSolverInterface *newSolver = newModel->solver();
    for (i = 0; i < numberSlacks; i++) {
      temp[i + numberIntegers_] = i + numberColumns;
      int iRow = rows[i];
      double value = element[i];
      double lowerValue = 0.0;
      double upperValue = 1.0;
      double objValue = 0.0;
      CoinPackedVector column(1, &iRow, &value);
      newSolver->addCol(column, lowerValue, upperValue, objValue);
      // set integer
      newSolver->setInteger(numberColumns + i);
      if (value > 0)
        newSolver->setRowLower(iRow, rowUpper[iRow]);
      else
        newSolver->setRowUpper(iRow, rowLower[iRow]);
    }
    // replace list of integers
    for (i = 0; i < newModel->numberObjects_; i++)
      delete newModel->object_[i];
    newModel->numberObjects_ = 0;
    delete[] newModel->object_;
    newModel->object_ = nullptr;
    newModel->findIntegers(true); // Set up all integer objects
    for (i = 0; i < numberIntegers_; i++) {
      newModel->modifiableObject(i)->setPriority(object_[i]->priority());
    }
    if (originalColumns_) {
      // old model had originalColumns
      delete[] newModel->originalColumns_;
      newModel->originalColumns_ = new int[numberColumns + numberSlacks];
      memcpy(newModel->originalColumns_, originalColumns_,
        numberColumns * sizeof(int));
      // mark as not in previous model
      for (i = numberColumns; i < numberColumns + numberSlacks; i++)
        newModel->originalColumns_[i] = -1;
    }
    delete[] rows;
    delete[] element;
    newModel->addObjects(numberCliques, object);
    assert(ownObjects_);
    for (; i < numberCliques; i++)
      delete object[i];
    delete[] object;
    newModel->synchronizeModel();
    return newModel;
  } else {
    assert(ownObjects_);
    if (numberCliques > 0) {
      addObjects(numberCliques, object);
      for (; i < numberCliques; i++)
        delete object[i];
      synchronizeModel();
    }
    delete[] object;
    delete[] rows;
    delete[] element;
    return this;
  }
}
// Fill in useful estimates
void CbcModel::pseudoShadow(int iActive)
{
  assert(iActive < 2 * 8 * 32 && iActive > -3);
  if (iActive == -1) {
    if (numberNodes_) {
      // zero out
      for (int i = 0; i < numberObjects_; i++) {
        CbcSimpleIntegerDynamicPseudoCost *obj1 = dynamic_cast< CbcSimpleIntegerDynamicPseudoCost * >(object_[i]);
        if (obj1) {
          // assert (obj1->downShadowPrice()>0.0);
#define P_FACTOR 1.0
#ifndef JJF_ONE
          obj1->setDownShadowPrice(-P_FACTOR * obj1->downShadowPrice());
          obj1->setUpShadowPrice(-P_FACTOR * obj1->upShadowPrice());
#else
          double pCost;
          double sCost;
          pCost = obj1->downDynamicPseudoCost();
          sCost = P_FACTOR * obj1->downShadowPrice();
          if (!obj1->numberTimesDown() || sCost > pCost)
            obj1->updateDownDynamicPseudoCost(sCost);
          obj1->setDownShadowPrice(0.0);
          pCost = obj1->upDynamicPseudoCost();
          sCost = P_FACTOR * obj1->upShadowPrice();
          if (!obj1->numberTimesUp() || sCost > pCost)
            obj1->updateUpDynamicPseudoCost(sCost);
          obj1->setUpShadowPrice(0.0);
#endif
        }
      }
    }
    return;
  }
  bool doShadow = false;
  if (!iActive || iActive >= 32) {
    doShadow = true;
    if (iActive >= 32)
      iActive -= 32;
  }
  double *rowWeight = nullptr;
  double *columnWeight = nullptr;
  int numberColumns = solver_->getNumCols();
  int numberRows = solver_->getNumRows();
  // Column copy of matrix
  const double *element = solver_->getMatrixByCol()->getElements();
  const int *row = solver_->getMatrixByCol()->getIndices();
  const CoinBigIndex *columnStart = solver_->getMatrixByCol()->getVectorStarts();
  const int *columnLength = solver_->getMatrixByCol()->getVectorLengths();
  const double *dual = solver_->getRowPrice();
  const double *solution = solver_->getColSolution();
  const double *dj = solver_->getReducedCost();
  bool useMax = false;
  bool useAlpha = false;
  if (iActive) {
    // Use Patel and Chinneck ideas
    rowWeight = new double[numberRows];
    columnWeight = new double[numberColumns];
    // add in active constraints
    double tolerance = 1.0e-5;
    const double *rowLower = getRowLower();
    const double *rowUpper = getRowUpper();
    const double *rowActivity = solver_->getRowActivity();
    const double *lower = getColLower();
    const double *upper = getColUpper();
    CoinZeroN(rowWeight, numberRows);
    /* 1 A weight 1
           2 B weight 1/sum alpha
           3 L weight 1/number integer
           4 M weight 1/number active integer
           7 O weight 1/number integer and use alpha
           8 P weight 1/number active integer and use alpha
           9 up subtract 8 and use maximum
        */
    if (iActive > 8) {
      iActive -= 8;
      useMax = true;
    }
    if (iActive > 4) {
      iActive -= 4;
      useAlpha = true;
    }
    switch (iActive) {
      // A
    case 1:
      for (int iRow = 0; iRow < numberRows; iRow++) {
        if (rowActivity[iRow] > rowUpper[iRow] - tolerance || rowActivity[iRow] < rowLower[iRow] + tolerance) {
          rowWeight[iRow] = 1.0;
        }
      }
      break;
      // B
    case 2:
      for (int iColumn = 0; iColumn < numberColumns; iColumn++) {
        if (upper[iColumn] > lower[iColumn]) {
          CoinBigIndex start = columnStart[iColumn];
          CoinBigIndex end = start + columnLength[iColumn];
          for (CoinBigIndex j = start; j < end; j++) {
            int iRow = row[j];
            rowWeight[iRow] += fabs(element[j]);
          }
        }
      }
      for (int iRow = 0; iRow < numberRows; iRow++) {
        if (rowWeight[iRow])
          rowWeight[iRow] = 1.0 / rowWeight[iRow];
      }
      break;
      // L
    case 3:
      for (int jColumn = 0; jColumn < numberIntegers_; jColumn++) {
        int iColumn = integerVariable_[jColumn];
        if (upper[iColumn] > lower[iColumn]) {
          CoinBigIndex start = columnStart[iColumn];
          CoinBigIndex end = start + columnLength[iColumn];
          for (CoinBigIndex j = start; j < end; j++) {
            int iRow = row[j];
            rowWeight[iRow]++;
          }
        }
      }
      for (int iRow = 0; iRow < numberRows; iRow++) {
        if (rowWeight[iRow])
          rowWeight[iRow] = 1.0 / rowWeight[iRow];
      }
      break;
      // M
    case 4:
      for (int jColumn = 0; jColumn < numberIntegers_; jColumn++) {
        int iColumn = integerVariable_[jColumn];
        double value = solution[iColumn];
        if (fabs(value - floor(value + 0.5)) > 1.0e-5) {
          CoinBigIndex start = columnStart[iColumn];
          CoinBigIndex end = start + columnLength[iColumn];
          for (CoinBigIndex j = start; j < end; j++) {
            int iRow = row[j];
            rowWeight[iRow]++;
          }
        }
      }
      for (int iRow = 0; iRow < numberRows; iRow++) {
        if (rowWeight[iRow])
          rowWeight[iRow] = 1.0 / rowWeight[iRow];
      }
      break;
    }
    if (doShadow) {
      for (int iRow = 0; iRow < numberRows; iRow++) {
        rowWeight[iRow] *= dual[iRow];
      }
    }
    dual = rowWeight;
  }
  const double *objective = solver_->getObjCoefficients();
  double direction = solver_->getObjSenseInCbc();
  double *down = new double[numberColumns];
  double *up = new double[numberColumns];
  double upSum = 1.0e-20;
  double downSum = 1.0e-20;
  int numberIntegers = 0;
  if (doShadow) {
    // shadow prices
    if (!useMax) {
      for (int jColumn = 0; jColumn < numberIntegers_; jColumn++) {
        int iColumn = integerVariable_[jColumn];
        CoinBigIndex start = columnStart[iColumn];
        CoinBigIndex end = start + columnLength[iColumn];
        double upValue = 0.0;
        double downValue = 0.0;
        double value = direction * objective[iColumn];
        if (value) {
          if (value > 0.0)
            upValue += value;
          else
            downValue -= value;
        }
        for (CoinBigIndex j = start; j < end; j++) {
          int iRow = row[j];
          value = -dual[iRow];
          assert(fabs(dual[iRow]) < 1.0e50);
          if (value) {
            value *= element[j];
            if (value > 0.0)
              upValue += value;
            else
              downValue -= value;
          }
        }
        up[iColumn] = upValue;
        down[iColumn] = downValue;
        if (solver_->isInteger(iColumn)) {
          if (!numberNodes_ && handler_->logLevel() > 1)
            printf("%d - up %g down %g cost %g\n", iColumn, upValue, downValue,
              objective[iColumn]);
          upSum += upValue;
          downSum += downValue;
          numberIntegers++;
        }
      }
    } else {
      for (int jColumn = 0; jColumn < numberIntegers_; jColumn++) {
        int iColumn = integerVariable_[jColumn];
        CoinBigIndex start = columnStart[iColumn];
        CoinBigIndex end = start + columnLength[iColumn];
        double upValue = 0.0;
        double downValue = 0.0;
        double value = direction * objective[iColumn];
        if (value) {
          if (value > 0.0)
            upValue += value;
          else
            downValue -= value;
        }
        for (CoinBigIndex j = start; j < end; j++) {
          int iRow = row[j];
          value = -dual[iRow];
          if (value) {
            value *= element[j];
            if (value > 0.0)
              upValue = std::max(upValue, value);
            else
              downValue = std::max(downValue, -value);
          }
        }
        up[iColumn] = upValue;
        down[iColumn] = downValue;
        if (solver_->isInteger(iColumn)) {
          if (!numberNodes_ && handler_->logLevel() > 1)
            printf("%d - up %g down %g cost %g\n", iColumn, upValue, downValue,
              objective[iColumn]);
          upSum += upValue;
          downSum += downValue;
          numberIntegers++;
        }
      }
    }
  } else {
    for (int jColumn = 0; jColumn < numberIntegers_; jColumn++) {
      int iColumn = integerVariable_[jColumn];
      CoinBigIndex start = columnStart[iColumn];
      CoinBigIndex end = start + columnLength[iColumn];
      double upValue = 0.0;
      double downValue = 0.0;
      double value = direction * objective[iColumn];
      if (value) {
        if (value > 0.0)
          upValue += value;
        else
          downValue -= value;
      }
      double weight = 0.0;
      for (CoinBigIndex j = start; j < end; j++) {
        int iRow = row[j];
        value = -dual[iRow];
        double thisWeight = rowWeight[iRow];
        if (useAlpha)
          thisWeight *= fabs(element[j]);
        if (!useMax)
          weight += thisWeight;
        else
          weight = std::max(weight, thisWeight);
        if (value) {
          value *= element[j];
          if (value > 0.0)
            upValue += value;
          else
            downValue -= value;
        }
      }
      columnWeight[iColumn] = weight;
      // use dj if bigger
      double djValue = dj[iColumn];
      upValue = std::max(upValue, djValue);
      downValue = std::max(downValue, -djValue);
      up[iColumn] = upValue;
      down[iColumn] = downValue;
      if (solver_->isInteger(iColumn)) {
        if (!numberNodes_ && handler_->logLevel() > 1)
          printf("%d - dj %g up %g down %g cost %g\n", iColumn, djValue,
            upValue, downValue, objective[iColumn]);
        upSum += upValue;
        downSum += downValue;
        numberIntegers++;
      }
    }
    if (numberIntegers) {
      double averagePrice = (0.5 * (upSum + downSum)) / static_cast< double >(numberIntegers);
      // averagePrice *= 0.1;
      averagePrice *= 100.0;
      for (int iColumn = 0; iColumn < numberColumns; iColumn++) {
        double weight = columnWeight[iColumn];
        up[iColumn] += averagePrice * weight;
        down[iColumn] += averagePrice * weight;
      }
    }
  }
  delete[] rowWeight;
  delete[] columnWeight;
  if (numberIntegers) {
    double smallDown = 0.0001 * (downSum / static_cast< double >(numberIntegers));
    double smallUp = 0.0001 * (upSum / static_cast< double >(numberIntegers));
#define PSEUDO_FACTOR 5.0e-1
    double pseudoFactor = PSEUDO_FACTOR;
    // if (!numberNodes_)
    // pseudoFactor=0.0;
    for (int i = 0; i < numberObjects_; i++) {
      CbcSimpleIntegerDynamicPseudoCost *obj1 = dynamic_cast< CbcSimpleIntegerDynamicPseudoCost * >(object_[i]);
      if (obj1 && obj1->upShadowPrice() >= 0.0) {
        int iColumn = obj1->columnNumber();
        double upPseudoCost = obj1->upDynamicPseudoCost();
        double saveUp = upPseudoCost;
        upPseudoCost = std::max(pseudoFactor * upPseudoCost, smallUp);
        upPseudoCost = std::max(upPseudoCost, up[iColumn]);
        upPseudoCost = std::max(upPseudoCost, 0.001 * down[iColumn]);
        obj1->setUpShadowPrice(upPseudoCost);
        if (upPseudoCost > saveUp && !numberNodes_ && handler_->logLevel() > 1)
          printf("For %d up went from %g to %g\n", iColumn, saveUp,
            upPseudoCost);
        double downPseudoCost = obj1->downDynamicPseudoCost();
        double saveDown = downPseudoCost;
        downPseudoCost = std::max(pseudoFactor * downPseudoCost, smallDown);
        downPseudoCost = std::max(downPseudoCost, down[iColumn]);
        downPseudoCost = std::max(downPseudoCost, 0.001 * up[iColumn]);
        obj1->setDownShadowPrice(downPseudoCost);
        if (downPseudoCost > saveDown && !numberNodes_ && handler_->logLevel() > 1)
          printf("For %d down went from %g to %g\n", iColumn, saveDown,
            downPseudoCost);
      }
    }
  }
  delete[] down;
  delete[] up;
}

/*
  Set branching priorities.

  Setting integer priorities looks pretty robust; the call to findIntegers
  makes sure that SimpleInteger objects are in place. Setting priorities for
  other objects is entirely dependent on their existence, and the routine may
  quietly fail in several directions.
*/

void CbcModel::passInPriorities(const int *priorities, bool ifObject)
{
  findIntegers(false);
  int i;
  if (priorities) {
    int i0 = 0;
    int i1 = numberObjects_ - 1;
    if (ifObject) {
      for (i = numberIntegers_; i < numberObjects_; i++) {
        object_[i]->setPriority(priorities[i - numberIntegers_]);
      }
      i0 = numberIntegers_;
    } else {
      for (i = 0; i < numberIntegers_; i++) {
        object_[i]->setPriority(priorities[i]);
      }
      i1 = numberIntegers_ - 1;
    }
    messageHandler()->message(CBC_PRIORITY, messages())
      << i0 << i1 << numberObjects_ << CoinMessageEol;
  }
}

// Delete all object information
void CbcModel::deleteObjects(bool getIntegers)
{
  if (ownObjects_) {
    int i;
    for (i = 0; i < numberObjects_; i++)
      delete object_[i];
    delete[] object_;
  }
  object_ = nullptr;
  numberObjects_ = 0;
  if (getIntegers && ownObjects_)
    findIntegers(true);
}

/*!
  Ensure all attached objects (OsiObjects, heuristics, and cut
  generators) point to this model.
*/
void CbcModel::synchronizeModel()
{
  if (!numberObjects_)
    return;
  int i;
  for (i = 0; i < numberHeuristics_; i++)
    heuristic_[i]->setModel(this);
  for (i = 0; i < numberObjects_; i++) {
    CbcObject *obj = dynamic_cast< CbcObject * >(object_[i]);
    if (obj) {
      obj->setModel(this);
      obj->setPosition(i);
    }
  }
  for (i = 0; i < numberCutGenerators_; i++)
    generator_[i]->refreshModel(this);

  if (!solverCharacteristics_) {
    OsiBabSolver *solverCharacteristics = dynamic_cast< OsiBabSolver * >(solver_->getAuxiliaryInfo());
    if (solverCharacteristics) {
      solverCharacteristics_ = solverCharacteristics;
    } else {
      // replace in solver
      OsiBabSolver defaultC;
      solver_->setAuxiliaryInfo(&defaultC);
      solverCharacteristics_ = dynamic_cast< OsiBabSolver * >(solver_->getAuxiliaryInfo());
    }
  }

  solverCharacteristics_->setSolver(solver_);
}

// Fill in integers and create objects

/**
  The routine first does a scan to count the number of integer variables.
  It then creates an array, integerVariable_, to store the indices of the
  integer variables, and an array of `objects', one for each variable.

  The scan is repeated, this time recording the index of each integer
  variable in integerVariable_, and creating an CbcSimpleInteger object that
  contains information about the integer variable. Initially, this is just
  the index and upper & lower bounds.

  \todo
  Note the assumption in cbc that the first numberIntegers_ objects are
  CbcSimpleInteger. In particular, the code which handles the startAgain
  case assumes that if the object_ array exists it can simply replace the first
  numberInteger_ objects. This is arguably unsafe.

  I am going to re-order if necessary
*/

void CbcModel::findIntegers(bool startAgain, int type)
{
  assert(solver_);
  /*
      No need to do this if we have previous information, unless forced to start
      over.
    */
  if (numberIntegers_ && !startAgain && object_)
    return;
  /*
      Clear out the old integer variable list, then count the number of integer
      variables.
    */
  delete[] integerVariable_;
  integerVariable_ = nullptr;
  numberIntegers_ = 0;
  int numberColumns = getNumCols();
  int iColumn;
  for (iColumn = 0; iColumn < numberColumns; iColumn++) {
    if (isInteger(iColumn))
      numberIntegers_++;
  }
  // Find out how many old non-integer objects there are
  int nObjects = 0;
  OsiObject **oldObject = object_;
  int iObject;
  // also see where old ones were
  char *mark = new char[numberColumns];
  CoinZeroN(mark, numberColumns);
  int iPriority = -100000;
  for (iObject = 0; iObject < numberObjects_; iObject++) {
    iPriority = std::max(iPriority, object_[iObject]->priority());
    CbcSimpleInteger *obj = dynamic_cast< CbcSimpleInteger * >(oldObject[iObject]);
    if (obj) {
      int iColumn = obj->columnNumber();
      if (iColumn >= 0 && iColumn < numberColumns)
        mark[iColumn] = 1;
      delete oldObject[iObject];
    } else {
      oldObject[nObjects++] = oldObject[iObject];
    }
  }
  // See if there any SOS
  if (!nObjects) {
    OsiClpSolverInterface *clpSolver = dynamic_cast< OsiClpSolverInterface * >(solver_);
    if (clpSolver && (clpSolver->numberSOS() || clpSolver->numberObjects())) {
      // deal with sos
      const CoinSet *setInfo = clpSolver->setInfo();
      int numberSOS = clpSolver->numberSOS();
      if (numberSOS) {
        nObjects = 0;
        delete[] oldObject;
        oldObject = new OsiObject *[numberSOS];
        for (int i = 0; i < numberSOS; i++) {
          int type = setInfo[i].setType();
          int n = setInfo[i].numberEntries();
          const int *which = setInfo[i].which();
          const double *weights = setInfo[i].weights();
          oldObject[nObjects++] = new CbcSOS(this, n, which, weights, i, type);
        }
      } else {
        // objects - only works with SOS at present
        int numberObjects = clpSolver->numberObjects();
        nObjects = 0;
        delete[] oldObject;
        oldObject = new OsiObject *[numberObjects];
        OsiObject **osiObjects = clpSolver->objects();
        for (int i = 0; i < numberObjects; i++) {
          OsiSOS *obj = dynamic_cast< OsiSOS * >(osiObjects[i]);
          if (obj) {
            int type = obj->setType();
            int n = obj->numberMembers();
            const int *which = obj->members();
            const double *weights = obj->weights();
            oldObject[nObjects++] = new CbcSOS(this, n, which, weights, i, type);
          }
        }
      }
    }
  }

  /*
      Found any? Allocate an array to hold the indices of the integer variables.
      Make a large enough array for all objects
    */
  delete[] integerVariable_;
  object_ = new OsiObject *[numberIntegers_ + nObjects];
  numberObjects_ = numberIntegers_ + nObjects;
  integerVariable_ = new int[numberIntegers_];
  /*
      Walk the variables again, filling in the indices and creating objects for
      the integer variables. Initially, the objects hold the index and upper &
      lower bounds.
    */
  numberIntegers_ = 0;
  if (type == 2)
    continuousPriority_ = iPriority + 1;
  for (iColumn = 0; iColumn < numberColumns; iColumn++) {
    if (isInteger(iColumn)) {
      if (!type) {
        object_[numberIntegers_] = new CbcSimpleInteger(this, iColumn);
      } else if (type == 1) {
        object_[numberIntegers_] = new CbcSimpleIntegerPseudoCost(this, iColumn, 0.3);
      } else if (type == 2) {
        object_[numberIntegers_] = new CbcSimpleInteger(this, iColumn);
        if (mark[iColumn]) {
          // could up priority on costs if all costs same??
        } else {
          object_[numberIntegers_]->setPriority(iPriority + 1);
        }
      }
      integerVariable_[numberIntegers_++] = iColumn;
    }
  }
  delete[] mark;
  // Now append other objects, if any
  if (nObjects > 0)
    memcpy(object_ + numberIntegers_, oldObject, nObjects * sizeof(OsiObject *));
  // Delete old array (just array)
  delete[] oldObject;

  if (!numberObjects_)
    handler_->message(CBC_NOINT, messages_) << CoinMessageEol;
}
/* If numberBeforeTrust >0 then we are going to use CbcBranchDynamic.
   Scan and convert CbcSimpleInteger objects
*/
void CbcModel::convertToDynamic()
{
  int iObject;
  const double *cost = solver_->getObjCoefficients();
  bool allDynamic = true;
#if DETERMINISTIC_TUNING == 4
  // do later
  int *original = nullptr;
  OsiObject **originalObj = nullptr;
  int jObject = 0;
  int jColumn = 0;
  int nOriginalObj = 0;
  int nOriginalColumns = 0;
#endif
  for (iObject = 0; iObject < numberObjects_; iObject++) {
    CbcSimpleInteger *obj1 = dynamic_cast< CbcSimpleInteger * >(object_[iObject]);
    CbcSimpleIntegerPseudoCost *obj1a = dynamic_cast< CbcSimpleIntegerPseudoCost * >(object_[iObject]);
    CbcSimpleIntegerDynamicPseudoCost *obj2 = dynamic_cast< CbcSimpleIntegerDynamicPseudoCost * >(object_[iObject]);
    if (obj1 && !obj2) {
      // replace
      int iColumn = obj1->columnNumber();
      int priority = obj1->priority();
      int preferredWay = obj1->preferredWay();
      double costValue = std::max(1.0e-5, fabs(cost[iColumn]));
      // treat as if will cost what it says up
      double upCost = costValue;
#ifndef BRANCH_BREAKEVEN
#define BRANCH_BREAKEVEN 0.3
#else
      preferredWay = 1;
#endif
      // and balance at breakeven of 0.3
      double downCost = ((1.0 - BRANCH_BREAKEVEN) * upCost) / BRANCH_BREAKEVEN;
      if (obj1a) {
        upCost = obj1a->upPseudoCost();
        downCost = obj1a->downPseudoCost();
      }
      delete object_[iObject];
#if DETERMINISTIC_TUNING != 4
      CbcSimpleIntegerDynamicPseudoCost *newObject = new CbcSimpleIntegerDynamicPseudoCost(this, iColumn, 1.0e0 * downCost,
        1.0e0 * upCost);
      // newObject->setNumberBeforeTrust(numberBeforeTrust_);
      newObject->setPriority(priority);
#else
      CbcSimpleIntegerDynamicPseudoCost *newObject;
      if (!original) {
        newObject = new CbcSimpleIntegerDynamicPseudoCost(this, iColumn, 1.0e0 * downCost,
          1.0e0 * upCost);
        // newObject->setNumberBeforeTrust(numberBeforeTrust_);
        newObject->setPriority(priority);
        newObject->setPreferredWay(preferredWay);
      } else {
        int jColumn = original[iColumn];
        CbcSimpleIntegerDynamicPseudoCost *obj4 = nullptr;
        for (; jObject < nOriginalObj; jObject++) {
          obj4 = dynamic_cast< CbcSimpleIntegerDynamicPseudoCost * >(originalObj[jObject]);
          if (obj4) {
            int kColumn = obj4->columnNumber();
            if (kColumn < jColumn) {
              continue;
            } else if (kColumn > jColumn) {
              // give up
              jObject = nOriginalObj;
            } else {
              // found
              jColumn++;
              break;
            }
          }
        }
        newObject = new CbcSimpleIntegerDynamicPseudoCost(this, iColumn);
        if (jObject < nOriginalObj)
          newObject->copySome(obj4);
        // newObject->setNumberBeforeTrust(numberBeforeTrust_);
        newObject->setPriority(priority);
        newObject->setPreferredWay(preferredWay);
      }
#endif
      newObject->setPosition(iObject);
      newObject->setPreferredWay(preferredWay);
      object_[iObject] = newObject;
    } else if (!obj2) {
      CbcObject *obj3 = dynamic_cast< CbcObject * >(object_[iObject]);
      if (!obj3 || !obj3->optionalObject())
        allDynamic = false;
    } else {
      // synchronize trust
      // obj2->setNumberBeforeTrust(numberBeforeTrust_);
    }
  }
  if (branchingMethod_) {
    if ((branchingMethod_->whichMethod() & 1) == 0 && !branchingMethod_->chooseMethod()) {
      // Need a method which can do better
      delete branchingMethod_;
      branchingMethod_ = nullptr;
    }
  }
  if (allDynamic)
    ownership_ |= 0x40000000;
  if (!branchingMethod_ && allDynamic) {
    // create one
    branchingMethod_ = new CbcBranchDynamicDecision();
  }
#ifdef SWITCH_VARIABLES
  // see if any switching variables
  if (numberIntegers_ < solver_->getNumCols())
    findSwitching();
#endif
  synchronizeNumberBeforeTrust();
}
#ifdef SWITCH_VARIABLES
// Convert Dynamic to Switching
int CbcModel::findSwitching()
{
  if ((moreSpecialOptions2_ & 1) == 0)
    return 0;
  const CoinPackedMatrix *rowCopy = solver_->getMatrixByRow();
  const int *column = rowCopy->getIndices();
  const int *rowLength = rowCopy->getVectorLengths();
  const CoinBigIndex *rowStart = rowCopy->getVectorStarts();
  const double *rowLower = solver_->getRowLower();
  const double *rowUpper = solver_->getRowUpper();
  const double *columnLower = solver_->getColLower();
  const double *columnUpper = solver_->getColUpper();
  const double *element = rowCopy->getElements();
  // const double * element = solver_->getMatrixByCol()->getElements();
  const int *row = solver_->getMatrixByCol()->getIndices();
  const CoinBigIndex *columnStart = solver_->getMatrixByCol()->getVectorStarts();
  const int *columnLength = solver_->getMatrixByCol()->getVectorLengths();
  int numberRows = solver_->getNumRows();
  int numberColumns = solver_->getNumCols();
  int *sort = new int[2 * numberRows + 2 + numberColumns];
  int *whichRow = sort + numberRows + 1;
  int *marked = whichRow + numberRows + 1;
  memset(marked, 0, numberColumns * sizeof(int));
  int nnSwitch = 0;
  int nnSwitchTotal = 0;
  int n2Switch = 0;
  double largeRatio1 = 1000.0;
  double largeRatio2 = 100.0;
  for (int i = 0; i < numberIntegers_; i++) {
    int iColumn = integerVariable_[i];
    if (columnLower[iColumn] || columnUpper[iColumn] != 1.0)
      continue;
    if (!dynamic_cast< CbcSimpleInteger * >(object_[i]))
      continue;
    int nAdd = 0;
    bool takeThis = false;
    CoinBigIndex start = columnStart[iColumn];
    CoinBigIndex end = start + columnLength[iColumn];
    for (CoinBigIndex j = start; j < end; j++) {
      int iRow = row[j];
      if (rowLength[iRow] != 2) {
        continue;
      }
      // for now just 0.0 in rhs
      if (!rowLower[iRow]) {
        if (rowUpper[iRow] != COIN_DBL_MAX)
          continue;
      } else if (rowLower[iRow] != -COIN_DBL_MAX) {
        continue;
      } else if (rowUpper[iRow]) {
        continue;
      }
      CoinBigIndex k = rowStart[iRow];
      double bValue, cValue;
      int cColumn;
      if (column[k] == iColumn) {
        bValue = element[k];
        cValue = element[k + 1];
        cColumn = column[k + 1];
      } else {
        bValue = element[k + 1];
        cValue = element[k];
        cColumn = column[k];
      }
      if (solver_->isInteger(cColumn))
        continue;
      if (columnLower[cColumn] < 0.0)
        continue;
      if (bValue * cValue > 0.0)
        continue;
      if (fabs(bValue) > largeRatio1 * fabs(cValue))
        takeThis = true;
      // add to list
      whichRow[nAdd] = iRow;
      sort[nAdd++] = cColumn;
    }
    if (nAdd) {
      n2Switch++;
      CoinSort_2(sort, sort + nAdd, whichRow);
      int last = sort[0];
      for (int k = 1; k < nAdd; k++) {
        if (sort[k] == last)
          takeThis = true;
        else
          last = sort[k];
      }
      if (takeThis) {
        int last = sort[0];
        marked[last]++;
        for (int k = 1; k < nAdd; k++) {
          if (sort[k] != last) {
            last = sort[k];
            marked[last]++;
          }
        }
        // printf("Column %d has %d other columns\n",iColumn,nAdd);
        sort[nAdd] = COIN_INT_MAX;
        whichRow[nAdd] = COIN_INT_MAX;
        CbcSimpleIntegerDynamicPseudoCost *thisOne = dynamic_cast< CbcSimpleIntegerDynamicPseudoCost * >(object_[i]);
        if (thisOne) {
          assert(iColumn == thisOne->columnNumber());
          object_[i] = new CbcSwitchingBinary(thisOne, nAdd, sort, whichRow);
          delete thisOne;
        } else {
          CbcSimpleInteger *thisOne = dynamic_cast< CbcSimpleInteger * >(object_[i]);
          assert(thisOne);
          assert(iColumn == thisOne->columnNumber());
          CbcSimpleIntegerDynamicPseudoCost tempObj(this, iColumn, 0.1);
          object_[i] = new CbcSwitchingBinary(&tempObj, nAdd, sort, whichRow);
          delete thisOne;
        }
      }
    }
    // see if there is an interesting row
    for (CoinBigIndex j = start; j < end; j++) {
      int iRow = row[j];
      // for now just 0.0 in rhs
      if (!rowLower[iRow]) {
        if (rowUpper[iRow] != COIN_DBL_MAX)
          continue;
      } else if (rowLower[iRow] != -COIN_DBL_MAX) {
        continue;
      } else if (rowUpper[iRow]) {
        continue;
      }
      int nOther = 0;
      double bEl = 0.0;
      double cMax = -COIN_DBL_MAX;
      double cMin = COIN_DBL_MAX;
      for (CoinBigIndex k = rowStart[iRow];
        k < rowStart[iRow] + rowLength[iRow]; k++) {
        int jColumn = column[k];
        if (jColumn == iColumn) {
          bEl = element[k];
        } else {
          sort[nOther++] = jColumn;
          if (solver_->isInteger(jColumn)) {
            cMin = -1.0;
            cMax = 1.0;
            break;
          } else {
            cMax = std::max(cMax, element[k]);
            cMin = std::min(cMin, element[k]);
            if (columnLower[jColumn] < 0.0) {
              cMin = -1.0;
              cMax = 1.0;
              break;
            }
          }
        }
      }
      double largestC = std::max(fabs(cMin), fabs(cMax));
      if (((cMin > 0.0 && bEl < 0.0 && !rowUpper[iRow]) || (cMin < 0.0 && bEl > 0.0 && !rowLower[iRow])) && cMin * cMax > 0.0 && fabs(bEl) > largeRatio2 * largestC) {
        // forces to zero
        CbcSwitchingBinary *object = dynamic_cast< CbcSwitchingBinary * >(object_[i]);
        if (!object) {
          // create empty one
          CbcSimpleIntegerDynamicPseudoCost *thisOne = dynamic_cast< CbcSimpleIntegerDynamicPseudoCost * >(object_[i]);
          if (thisOne) {
            assert(iColumn == thisOne->columnNumber());
            object = new CbcSwitchingBinary(thisOne, 0, sort, whichRow);
            delete thisOne;
          } else {
            CbcSimpleInteger *thisOne = dynamic_cast< CbcSimpleInteger * >(object_[i]);
            assert(thisOne);
            assert(iColumn == thisOne->columnNumber());
            CbcSimpleIntegerDynamicPseudoCost tempObj(this, iColumn, 0.1);
            object = new CbcSwitchingBinary(&tempObj, 0, sort, whichRow);
            delete thisOne;
          }
          object_[i] = object;
        }
        object->addZeroSwitches(nOther, sort);
        nnSwitch++;
        nnSwitchTotal += nOther;
      }
    }
  }
  if (n2Switch + nnSwitch) {
    if (handler_->logLevel() > 2)
      printf("%d two switch variables - %d multi (total multi %d)\n", n2Switch,
        nnSwitch, nnSwitchTotal);
    memset(whichRow, 0, (numberRows + 1) * sizeof(int));
    for (int i = 0; i < numberColumns; i++) {
      whichRow[marked[i]]++;
    }
    if (handler_->logLevel() > 2) {
      for (int i = 0; i < numberRows + 1; i++) {
        if (whichRow[i])
          printf("%d variables have %d switches\n", whichRow[i], i);
      }
    }
  }
  delete[] sort;
  // say switches exist
  if (n2Switch + nnSwitch)
    moreSpecialOptions2_ |= 4;
  return n2Switch + nnSwitch;
}
// Fix associated variables
int CbcModel::fixAssociated(OsiSolverInterface *solver, int cleanBasis)
{
  int nChanged = 0;
  if ((moreSpecialOptions2_ & 4) != 0) {
    int n = -1;
    while (n) {
      n = 0;
      for (int i = 0; i < numberObjects_; i++) {
        CbcSwitchingBinary *object = dynamic_cast< CbcSwitchingBinary * >(object_[i]);
        if (object) {
          n += object->setAssociatedBounds(solver, cleanBasis);
        }
      }
      nChanged += n;
    }
  }
  return nChanged;
}
/* Debug associated variables
   printLevel - 1 summary if bad on fixed
                2 summary if bad on satisfied
                3 for individuals
 */
int CbcModel::checkAssociated(const OsiSolverInterface *solver,
  const double *solution, int printLevel)
{
  int nBad = 0;
  int nBadFixed = 0;
  if ((moreSpecialOptions2_ & 4) != 0) {
    int nAt0 = 0;
    int nAt1 = 0;
    int nBetween = 0;
    for (int i = 0; i < numberObjects_; i++) {
      CbcSwitchingBinary *object = dynamic_cast< CbcSwitchingBinary * >(object_[i]);
      if (object) {
        int state[3];
        nBad += object->checkAssociatedBounds(solver, solution, printLevel,
          state, nBadFixed);
        if (state[0] == 0)
          nBetween++;
        else if (state[0] == -1)
          nAt0++;
        else
          nAt1++;
      }
    }
    if (handler_->logLevel() > 2) {
      if (printLevel > 1 || (printLevel == 1 && nBadFixed)) {
        printf("%d switches, %d at 0, %d at 1, %d between - %d bad values (%d "
               "when fixed)\n",
          nBetween + nAt0 + nAt1, nAt0, nAt1, nBetween, nBad, nBadFixed);
        if (nBadFixed && printLevel != 3)
          checkAssociated(solver, solution, 3);
      }
    }
  }
  return nBad;
}
#endif
// Set numberBeforeTrust in all objects
void CbcModel::synchronizeNumberBeforeTrust(int type)
{
  int iObject;
  for (iObject = 0; iObject < numberObjects_; iObject++) {
    CbcSimpleIntegerDynamicPseudoCost *obj2 = dynamic_cast< CbcSimpleIntegerDynamicPseudoCost * >(object_[iObject]);
    if (obj2) {
      // synchronize trust
      if (!type) {
        obj2->setNumberBeforeTrust(numberBeforeTrust_);
      } else if (type == 1) {
        int value = obj2->numberBeforeTrust();
        value = (value * 11) / 10 + 1;
        value = std::max(numberBeforeTrust_, value);
        obj2->setNumberBeforeTrust(value);
      } else {
        assert(type == 2);
        int value = obj2->numberBeforeTrust();
        int n = std::max(obj2->numberTimesDown(), obj2->numberTimesUp());
        if (n >= value) {
          value = std::min(std::min(n + 1, 3 * (value + 1) / 2),
            5 * numberBeforeTrust_);
          obj2->setNumberBeforeTrust(value);
        }
      }
    }
  }
}

/* Add in any object information (objects are cloned - owner can delete
   originals */
void CbcModel::addObjects(int numberObjects, CbcObject **objects)
{
  // If integers but not enough objects fudge
  if (numberIntegers_ > numberObjects_ || !numberObjects_)
    findIntegers(true);
  /* But if incoming objects inherit from simple integer we just want
       to replace */
  int numberColumns = solver_->getNumCols();
  /** mark is -1 if not integer, >=0 if using existing simple integer and
        >=numberColumns if using new integer */
  int *mark = new int[numberColumns];
  int i;
  for (i = 0; i < numberColumns; i++)
    mark[i] = -1;
  int newNumberObjects = numberObjects;
  int newIntegers = 0;
  for (i = 0; i < numberObjects; i++) {
    CbcSimpleInteger *obj = dynamic_cast< CbcSimpleInteger * >(objects[i]);
    if (obj) {
      int iColumn = obj->columnNumber();
      assert(iColumn >= 0);
      mark[iColumn] = i + numberColumns;
      newIntegers++;
    }
  }
  // and existing
  for (i = 0; i < numberObjects_; i++) {
    CbcSimpleInteger *obj = dynamic_cast< CbcSimpleInteger * >(object_[i]);
    if (obj) {
      int iColumn = obj->columnNumber();
      if (mark[iColumn] < 0) {
        newIntegers++;
        newNumberObjects++;
        mark[iColumn] = i;
      }
    } else {
      // some other object - keep
      newNumberObjects++;
    }
  }
  delete[] integerVariable_;
  integerVariable_ = nullptr;
#if COIN_DEVELOP > 1
  if (newIntegers != numberIntegers_)
    printf("changing number of integers from %d to %d\n", numberIntegers_,
      newIntegers);
#endif
  numberIntegers_ = newIntegers;
  integerVariable_ = new int[numberIntegers_];
  OsiObject **temp = new OsiObject *[newNumberObjects];
  // Put integers first
  newIntegers = 0;
  numberIntegers_ = 0;
  for (i = 0; i < numberColumns; i++) {
    int which = mark[i];
    if (which >= 0) {
      if (!isInteger(i)) {
        newIntegers++;
        solver_->setInteger(i);
      }
      if (which < numberColumns) {
        temp[numberIntegers_] = object_[which];
        object_[which] = nullptr;
      } else {
        temp[numberIntegers_] = objects[which - numberColumns]->clone();
      }
      integerVariable_[numberIntegers_++] = i;
    }
  }
#if COIN_DEVELOP > 1
  if (newIntegers)
    printf("%d variables were declared integer\n", newIntegers);
#endif
  int n = numberIntegers_;
  // Now rest of old
  for (i = 0; i < numberObjects_; i++) {
    if (object_[i]) {
      CbcSimpleInteger *obj = dynamic_cast< CbcSimpleInteger * >(object_[i]);
      if (obj) {
        delete object_[i];
      } else {
        temp[n++] = object_[i];
      }
    }
  }
  // and rest of new
  for (i = 0; i < numberObjects; i++) {
    CbcSimpleInteger *obj = dynamic_cast< CbcSimpleInteger * >(objects[i]);
    if (!obj) {
      temp[n] = objects[i]->clone();
      CbcObject *obj = dynamic_cast< CbcObject * >(temp[n]);
      if (obj)
        obj->setModel(this);
      n++;
    }
  }
  delete[] mark;
  assert(ownObjects_);
  delete[] object_;
  object_ = temp;
  assert(n == newNumberObjects);
  numberObjects_ = newNumberObjects;
}
/* Add in any object information (objects are cloned - owner can delete
   originals */
void CbcModel::addObjects(int numberObjects, OsiObject **objects)
{
  // If integers but not enough objects fudge
  if (numberIntegers_ > numberObjects_)
    findIntegers(true);
  /* But if incoming objects inherit from simple integer we just want
       to replace */
  int numberColumns = solver_->getNumCols();
  /** mark is -1 if not integer, >=0 if using existing simple integer and
        >=numberColumns if using new integer */
  int *mark = new int[numberColumns];
  int i;
  for (i = 0; i < numberColumns; i++)
    mark[i] = -1;
  int newNumberObjects = numberObjects;
  int newIntegers = 0;
  for (i = 0; i < numberObjects; i++) {
    CbcSimpleInteger *obj = dynamic_cast< CbcSimpleInteger * >(objects[i]);
    if (obj) {
      int iColumn = obj->columnNumber();
      mark[iColumn] = i + numberColumns;
      newIntegers++;
    } else {
      OsiSimpleInteger *obj2 = dynamic_cast< OsiSimpleInteger * >(objects[i]);
      if (obj2) {
        // Osi takes precedence
        int iColumn = obj2->columnNumber();
        mark[iColumn] = i + numberColumns;
        newIntegers++;
      }
    }
  }
  // and existing
  for (i = 0; i < numberObjects_; i++) {
    CbcSimpleInteger *obj = dynamic_cast< CbcSimpleInteger * >(object_[i]);
    if (obj) {
      int iColumn = obj->columnNumber();
      if (mark[iColumn] < 0) {
        newIntegers++;
        newNumberObjects++;
        mark[iColumn] = i;
      }
    } else {
      newNumberObjects++;
    }
  }
  delete[] integerVariable_;
  integerVariable_ = nullptr;
#if COIN_DEVELOP > 1
  if (newIntegers != numberIntegers_)
    printf("changing number of integers from %d to %d\n", numberIntegers_,
      newIntegers);
#endif
  numberIntegers_ = newIntegers;
  integerVariable_ = new int[numberIntegers_];
  OsiObject **temp = new OsiObject *[newNumberObjects];
  // Put integers first
  newIntegers = 0;
  numberIntegers_ = 0;
  for (i = 0; i < numberColumns; i++) {
    int which = mark[i];
    if (which >= 0) {
      if (!isInteger(i)) {
        newIntegers++;
        solver_->setInteger(i);
      }
      if (which < numberColumns) {
        temp[numberIntegers_] = object_[which];
        object_[which] = nullptr;
      } else {
        temp[numberIntegers_] = objects[which - numberColumns]->clone();
      }
      integerVariable_[numberIntegers_++] = i;
    }
  }
#if COIN_DEVELOP > 1
  if (newIntegers)
    printf("%d variables were declared integer\n", newIntegers);
#endif
  int n = numberIntegers_;
  // Now rest of old
  for (i = 0; i < numberObjects_; i++) {
    if (object_[i]) {
      CbcSimpleInteger *obj = dynamic_cast< CbcSimpleInteger * >(object_[i]);
      if (obj) {
        delete object_[i];
      } else {
        temp[n++] = object_[i];
      }
    }
  }
  // and rest of new
  for (i = 0; i < numberObjects; i++) {
    CbcSimpleInteger *obj = dynamic_cast< CbcSimpleInteger * >(objects[i]);
    OsiSimpleInteger *obj2 = dynamic_cast< OsiSimpleInteger * >(objects[i]);
    if (!obj && !obj2) {
      temp[n] = objects[i]->clone();
      CbcObject *obj = dynamic_cast< CbcObject * >(temp[n]);
      if (obj)
        obj->setModel(this);
      n++;
    }
  }
  delete[] mark;
  assert(ownObjects_);
  delete[] object_;
  object_ = temp;
  assert(n == newNumberObjects);
  numberObjects_ = newNumberObjects;
}

/**
  This routine sets the objective cutoff value used for fathoming and
  determining monotonic variables.

  If the fathoming discipline is strict, a small tolerance is added to the
  new cutoff. This avoids problems due to roundoff when the target value
  is exact. The common example would be an IP with only integer variables in
  the objective. If the target is set to the exact value z of the optimum,
  it's possible to end up fathoming an ancestor of the solution because the
  solver returns z+epsilon.

  Determining if strict fathoming is needed is best done by analysis.
  In cbc, that's analyseObjective. The default is false.

  In cbc we always minimize so add epsilon
*/

void CbcModel::setCutoff(double value)

{
  dblParam_[CbcCurrentCutoff] = value;
  if (solver_) {
    // Solvers know about direction
    // but Clp tries to be too clever and flips twice!
    double direction = 1.0;
    if (!dynamic_cast< OsiClpSolverInterface * >(solver_) || !modelFlipped())
      direction = solver_->getObjSense();
    solver_->setDblParam(OsiDualObjectiveLimit, value * direction);
  }
}

/*
  Call this to really test if a valid solution can be feasible. The cutoff is
  passed in as a parameter so that we don't need to worry here after swapping
  solvers.  The solution is assumed to be numberColumns in size.  If
  fixVariables is true then the bounds of the continuous solver are updated.
  The routine returns the objective value determined by reoptimizing from
  scratch. If the solution is rejected, this will be worse than the cutoff.

  TODO: There's an issue with getting the correct cutoff value: We update the
        cutoff in the regular solver, but not in continuousSolver_. But our only
        use for continuousSolver_ is verifying candidate solutions. Would it
        make sense to update the cutoff? Then we wouldn't need to step around
        isDualObjectiveLimitReached().
*/
double CbcModel::checkSolution(double cutoff, double *solution,
  int fixVariables, double objectiveValue)

{
  int numberContinuousColumns = continuousSolver_->getNumCols();
  if (!solverCharacteristics_->solutionAddsCuts()) {
    // Can trust solution
    int numberColumns = solver_->getNumCols();
    OsiClpSolverInterface *clpContinuousSolver = dynamic_cast< OsiClpSolverInterface * >(continuousSolver_);
    // But not if odd solver
    if (dynamic_cast< CbcOsiSolver * >(continuousSolver_))
      clpContinuousSolver = nullptr;
    int modifiedTolerances = 0;
#ifndef CBC_LEAVE_PERTURBATION_ON_CHECK_SOLUTION
    int savePerturbation = -1;
#endif
#ifndef CBC_LEAVE_TOLERANCE_ON_CHECK_SOLUTION
    double savePrimalTolerance = 0.0;
#endif
#ifndef CBC_LEAVE_SCALING_ON_CHECK_SOLUTION
    int saveScaling = -1;
#endif
#define CBC_LEAVE_CRUNCH_ON_CHECK_SOLUTION // for now
#ifndef CBC_LEAVE_CRUNCH_ON_CHECK_SOLUTION
    int saveSpecialOptions = 0;
#endif
    if (clpContinuousSolver) {
      // be more accurate if possible
      ClpSimplex *clp = clpContinuousSolver->getModelPtr();
#ifndef CBC_LEAVE_PERTURBATION_ON_CHECK_SOLUTION
      savePerturbation = clp->perturbation();
#endif
#ifndef CBC_LEAVE_TOLERANCE_ON_CHECK_SOLUTION
      savePrimalTolerance = clp->primalTolerance();
#endif
#ifndef CBC_LEAVE_SCALING_ON_CHECK_SOLUTION
      saveScaling = clp->scalingFlag();
#endif
#ifndef CBC_LEAVE_TOLERANCE_ON_CHECK_SOLUTION
      if (savePrimalTolerance > 0.9999999e-7) {
        modifiedTolerances |= 1;
        clp->setPrimalTolerance(1.0e-8);
      }
#endif
#ifndef CBC_LEAVE_PERTURBATION_ON_CHECK_SOLUTION
      if (savePerturbation < 100) {
        modifiedTolerances |= 2;
        clp->setPerturbation(100);
      }
#endif
#ifndef CBC_LEAVE_SCALING_ON_CHECK_SOLUTION
      if (saveScaling) {
        modifiedTolerances |= 4;
        clp->scaling(0);
        clpContinuousSolver->setHintParam(OsiDoScale, false, OsiHintTry);
      }
#endif
#ifndef CBC_LEAVE_CRUNCH_ON_CHECK_SOLUTION
      modifiedTolerances |= 8;
      saveSpecialOptions = clpContinuousSolver->specialOptions();
      clpContinuousSolver->setSpecialOptions(saveSpecialOptions & (~1)); // switch off crunch
#endif
    }

    /*
          Grab the continuous solver (the pristine copy of the problem, made
       before starting to work on the root node). Save the bounds on the
       variables. Install the solution passed as a parameter, and copy it to the
       model's currentSolution_.

          TODO: This is a belt-and-suspenders approach. Once the code has
       settled a bit, we can cast a critical eye here.
        */
    OsiSolverInterface *saveSolver = solver_;
    if (continuousSolver_)
      solver_ = continuousSolver_;
    // save basis and solution
    CoinWarmStartBasis *basis = dynamic_cast< CoinWarmStartBasis * >(solver_->getWarmStart());
    assert(basis != nullptr);
    double *saveSolution = CoinCopyOfArray(solver_->getColSolution(), solver_->getNumCols());
    // move solution to continuous copy
    solver_->setColSolution(solution);
    // Put current solution in safe place
    // Point to current solution
    const double *save = testSolution_;
    // Safe as will be const inside infeasibility()
    testSolution_ = solver_->getColSolution();
    // memcpy(currentSolution_,solver_->getColSolution(),
    // numberColumns*sizeof(double));
    // solver_->messageHandler()->setLogLevel(4);

    // save original bounds
    double *saveUpper = new double[numberColumns];
    double *saveLower = new double[numberColumns];
    memcpy(saveUpper, getColUpper(), numberColumns * sizeof(double));
    memcpy(saveLower, getColLower(), numberColumns * sizeof(double));
    // #define CLP_INVESTIGATE4
#if CBC_USEFUL_PRINTING > 14
    {
      int nBad = checkAssociated(solver_, solver_->getColSolution(), 1);
      if (nBad)
        checkAssociated(solver_, solver_->getColSolution(), 3);
      double largestInfeasibility = 0.0;
      double primalTolerance;
      double offset;
      solver_->getDblParam(OsiObjOffset, offset);
      solver_->getDblParam(OsiPrimalTolerance, primalTolerance);
      const double *objective = getObjCoefficients();
      const double *rowLower = solver_->getRowLower();
      const double *rowUpper = solver_->getRowUpper();
      const double *columnLower = solver_->getColLower();
      const double *columnUpper = solver_->getColUpper();
      int numberRows = solver_->getNumRows();
      double *rowActivity = new double[numberRows];
      memset(rowActivity, 0, numberRows * sizeof(double));
      double *rowSum = new double[numberRows];
      memset(rowSum, 0, numberRows * sizeof(double));
      int *marked = new int[numberColumns];
      for (int i = 0; i < numberColumns; i++)
        marked[i] = -1;
      for (int i = 0; i < numberIntegers_; i++)
        marked[integerVariable_[i]] = -2;
      if ((moreSpecialOptions2_ & 4) != 0) {
        for (int i = 0; i < numberObjects_; i++) {
          CbcSwitchingBinary *object = dynamic_cast< CbcSwitchingBinary * >(object_[i]);
          if (object) {
            int iColumn = object->columnNumber();
            const int *other = object->otherVariable();
            marked[iColumn] = -3 - other[0];
            int n = object->numberOther();
            for (int k = 0; k < n; k++)
              marked[other[k]] = iColumn;
          }
        }
      }
      const double *element = solver_->getMatrixByCol()->getElements();
      const int *row = solver_->getMatrixByCol()->getIndices();
      const CoinBigIndex *columnStart = solver_->getMatrixByCol()->getVectorStarts();
      const int *columnLength = solver_->getMatrixByCol()->getVectorLengths();
      const CoinPackedMatrix *rowCopy = solver_->getMatrixByRow();
      const int *column = rowCopy->getIndices();
      const int *rowLength = rowCopy->getVectorLengths();
      const CoinBigIndex *rowStart = rowCopy->getVectorStarts();
      const double *elementByRow = rowCopy->getElements();
      double objValue = -offset;
      for (int iColumn = 0; iColumn < numberColumns; iColumn++) {
        double value = solution[iColumn];
        objValue += value * objective[iColumn];
        if (value > columnUpper[iColumn]) {
          if (value - columnUpper[iColumn] > 1.0e-8)
            printf("column %d has value %.12g above %.12g\n", iColumn, value,
              columnUpper[iColumn]);
          value = columnUpper[iColumn];
        } else if (value < columnLower[iColumn]) {
          if (value - columnLower[iColumn] < -1.0e-8)
            printf("column %d has value %.12g below %.12g\n", iColumn, value,
              columnLower[iColumn]);
          value = columnLower[iColumn];
        }
        if (value) {
          CoinBigIndex start = columnStart[iColumn];
          CoinBigIndex end = start + columnLength[iColumn];
          for (CoinBigIndex j = start; j < end; j++) {
            int iRow = row[j];
            rowActivity[iRow] += value * element[j];
            rowSum[iRow] += fabs(value * element[j]);
          }
        }
      }
      for (int i = 0; i < numberRows; i++) {
        double infeasibility = std::max(rowActivity[i] - rowUpper[i], rowLower[i] - rowActivity[i]);
        // but allow for errors
        double factor = std::max(1.0, rowSum[i] * 1.0e-3);
        if (infeasibility > largestInfeasibility * factor) {
          largestInfeasibility = infeasibility / factor;
          printf("Ainf of %g on row %d sum %g scaled %g\n", infeasibility, i,
            rowSum[i], largestInfeasibility);
          if (infeasibility > 1.0e10) {
            for (CoinBigIndex j = rowStart[i]; j < rowStart[i] + rowLength[i];
              j++) {
              printf("col %d element %g marked %d\n", column[j],
                elementByRow[j], marked[column[j]]);
            }
          }
        }
      }
      delete[] rowActivity;
      delete[] rowSum;
      delete[] marked;
      if (largestInfeasibility > 10.0 * primalTolerance)
        printf("Alargest infeasibility is %g - obj %g\n", largestInfeasibility,
          objValue);
      else
        printf("Afeasible (%g) - obj %g\n", largestInfeasibility, objValue);
    }
#endif
    // point to useful information
    OsiBranchingInformation usefulInfo = usefulInformation();

    /*
          Run through the objects and use feasibleRegion() to set variable
       bounds so as to fix the variables specified in the objects at their value
       in this solution. Since the object list contains (at least) one object
       for every integer variable, this has the effect of fixing all integer
       variables.
        */
    int i;
    for (i = 0; i < numberObjects_; i++)
      object_[i]->feasibleRegion(solver_, &usefulInfo);
    // If SOS then might have been declared infeasible (bad heuristic)
    {
      int numberColumns = solver_->getNumCols();
      const double *columnLower = solver_->getColLower();
      const double *columnUpper = solver_->getColUpper();
      bool looksGood = true;
      double primalTolerance;
      solver_->getDblParam(OsiPrimalTolerance, primalTolerance);
      for (int i = 0; i < numberColumns; i++) {
        if (columnUpper[i] < columnLower[i]-primalTolerance)
          looksGood = false;
      }
      if (!looksGood) {
        // not good
        messageHandler()->message(CBC_FPUMP2, messages())
          << "On closer inspection - solution discarded" << CoinMessageEol;
        objectiveValue = 1.0e50;
        for (int iColumn = 0; iColumn < numberColumns; iColumn++) {
          solver_->setColLower(iColumn, saveLower[iColumn]);
          solver_->setColUpper(iColumn, saveUpper[iColumn]);
        }
        delete[] saveLower;
        delete[] saveUpper;

        solver_->setColSolution(saveSolution);
        delete[] saveSolution;
        solver_->setWarmStart(basis);
        delete basis;
        /*
              Restore the usual solver.
            */
        solver_ = saveSolver;
        testSolution_ = save;
        if (modifiedTolerances) {
          // Restore
          ClpSimplex *clp = clpContinuousSolver->getModelPtr();
#ifndef CBC_LEAVE_TOLERANCE_ON_CHECK_SOLUTION
          clp->setPrimalTolerance(savePrimalTolerance);
#endif
#ifndef CBC_LEAVE_PERTURBATION_ON_CHECK_SOLUTION
          clp->setPerturbation(savePerturbation);
#endif
#ifndef CBC_LEAVE_SCALING_ON_CHECK_SOLUTION
          if (saveScaling) {
            clp->scaling(saveScaling);
            clpContinuousSolver->setHintParam(OsiDoScale, true, OsiHintTry);
          }
#endif
#ifndef CBC_LEAVE_CRUNCH_ON_CHECK_SOLUTION
          // Restore
          clpContinuousSolver->setSpecialOptions(saveSpecialOptions);
#endif
        }
        return 1.0e50;
      }
    }
#if CBC_USEFUL_PRINTING > 14
    {
      int nBad = checkAssociated(solver_, solver_->getColSolution(), 1);
      if (nBad)
        checkAssociated(solver_, solver_->getColSolution(), 3);
      double largestInfeasibility = 0.0;
      double primalTolerance;
      double offset;
      solver_->getDblParam(OsiObjOffset, offset);
      solver_->getDblParam(OsiPrimalTolerance, primalTolerance);
      const double *objective = getObjCoefficients();
      const double *rowLower = solver_->getRowLower();
      const double *rowUpper = solver_->getRowUpper();
      const double *columnLower = solver_->getColLower();
      const double *columnUpper = solver_->getColUpper();
      int numberRows = solver_->getNumRows();
      double *rowActivity = new double[numberRows];
      memset(rowActivity, 0, numberRows * sizeof(double));
      double *rowSum = new double[numberRows];
      memset(rowSum, 0, numberRows * sizeof(double));
      int *marked = new int[numberColumns];
      for (int i = 0; i < numberColumns; i++)
        marked[i] = -1;
      for (int i = 0; i < numberIntegers_; i++)
        marked[integerVariable_[i]] = -2;
      if ((moreSpecialOptions2_ & 4) != 0) {
        for (int i = 0; i < numberObjects_; i++) {
          CbcSwitchingBinary *object = dynamic_cast< CbcSwitchingBinary * >(object_[i]);
          if (object) {
            int iColumn = object->columnNumber();
            const int *other = object->otherVariable();
            marked[iColumn] = -3 - other[0];
            int n = object->numberOther();
            for (int k = 0; k < n; k++)
              marked[other[k]] = iColumn;
          }
        }
      }
      const double *element = solver_->getMatrixByCol()->getElements();
      const int *row = solver_->getMatrixByCol()->getIndices();
      const CoinBigIndex *columnStart = solver_->getMatrixByCol()->getVectorStarts();
      const int *columnLength = solver_->getMatrixByCol()->getVectorLengths();
      const CoinPackedMatrix *rowCopy = solver_->getMatrixByRow();
      const int *column = rowCopy->getIndices();
      const int *rowLength = rowCopy->getVectorLengths();
      const CoinBigIndex *rowStart = rowCopy->getVectorStarts();
      const double *elementByRow = rowCopy->getElements();
      double objValue = -offset;
      for (int iColumn = 0; iColumn < numberColumns; iColumn++) {
        double value = solution[iColumn];
        objValue += value * objective[iColumn];
        if (value > columnUpper[iColumn]) {
          if (value - columnUpper[iColumn] > 1.0e-8)
            printf("column %d has value %.12g above %.12g\n", iColumn, value,
              columnUpper[iColumn]);
          value = columnUpper[iColumn];
        } else if (value < columnLower[iColumn]) {
          if (value - columnLower[iColumn] < -1.0e-8)
            printf("column %d has value %.12g below %.12g\n", iColumn, value,
              columnLower[iColumn]);
          value = columnLower[iColumn];
        }
        if (value) {
          CoinBigIndex start = columnStart[iColumn];
          CoinBigIndex end = start + columnLength[iColumn];
          for (CoinBigIndex j = start; j < end; j++) {
            int iRow = row[j];
            rowActivity[iRow] += value * element[j];
            rowSum[iRow] += fabs(value * element[j]);
          }
        }
      }
      for (int i = 0; i < numberRows; i++) {
        double infeasibility = std::max(rowActivity[i] - rowUpper[i], rowLower[i] - rowActivity[i]);
        // but allow for errors
        double factor = std::max(1.0, rowSum[i] * 1.0e-3);
        if (infeasibility > largestInfeasibility * factor) {
          largestInfeasibility = infeasibility / factor;
          printf("inf of %g on row %d sum %g scaled %g\n", infeasibility, i,
            rowSum[i], largestInfeasibility);
          if (infeasibility > 1.0e10) {
            for (CoinBigIndex j = rowStart[i]; j < rowStart[i] + rowLength[i];
              j++) {
              printf("col %d element %g marked %d\n", column[j],
                elementByRow[j], marked[column[j]]);
            }
          }
        }
      }
      delete[] rowActivity;
      delete[] rowSum;
      delete[] marked;
      if (largestInfeasibility > 10.0 * primalTolerance)
        printf("Largest infeasibility is %g - obj %g\n", largestInfeasibility,
          objValue);
      else
        printf("Feasible (%g) - obj %g\n", largestInfeasibility, objValue);
    }
#endif
    // If relaxed then leave bounds on basic variables
    if (fixVariables == -1 && (specialOptions_ & 16) == 0) {
      CoinWarmStartBasis *basis = dynamic_cast< CoinWarmStartBasis * >(saveSolver->getWarmStart());
      assert(basis != nullptr);
      delete basis;
    }
    // We can switch off check
    if ((specialOptions_ & 4) == 0 && (moreSpecialOptions2_ & 10) != 8) {
      // Be on safe side - unless very few integers and large
      bool allSlack = (specialOptions_ & 2) == 0 && solverCharacteristics_->warmStart();
      if (numberIntegers_ * 4 > solver_->getNumCols() || solver_->getNumCols() < 10000)
        allSlack = true;
      if (allSlack) {
        /*
                  Remove any existing warm start information to be sure there is
           no residual influence on initialSolve().
                */
        CoinWarmStartBasis *slack = dynamic_cast< CoinWarmStartBasis * >(solver_->getEmptyWarmStart());
        solver_->setWarmStart(slack);
        delete slack;
      } else {
        if (bestSolutionBasis_.getNumStructural() == solver_->getNumCols() && bestSolutionBasis_.getNumArtificial() == solver_->getNumRows())
          solver_->setWarmStart(&bestSolutionBasis_);
      }
      // Give a hint to do dual
      bool saveTakeHint;
      OsiHintStrength saveStrength;
#ifndef NDEBUG
      bool gotHint = (solver_->getHintParam(OsiDoDualInInitial, saveTakeHint,
        saveStrength));
      assert(gotHint);
#else
      (solver_->getHintParam(OsiDoDualInInitial, saveTakeHint, saveStrength));
#endif
      solver_->setHintParam(OsiDoDualInInitial, true, OsiHintTry);
      solver_->initialSolve();
#ifdef SWITCH_VARIABLES
      if (solver_->isProvenOptimal()) {
        int nBad = checkAssociated(solver_, solver_->getColSolution(), 1);
        if (nBad)
          checkAssociated(solver_, solver_->getColSolution(), 3);
      }
#endif
      if (!solver_->isProvenOptimal()) {
#if CBC_FEASIBILITY_INVESTIGATE
        printf("checkSolution infeas! Retrying with primal.\n");
#endif
        // bool saveTakeHint;
        // OsiHintStrength saveStrength;
        // bool savePrintHint;
        // bool gotHint =
        // (solver_->getHintParam(OsiDoReducePrint,savePrintHint,saveStrength));
        // gotHint =
        // (solver_->getHintParam(OsiDoScale,saveTakeHint,saveStrength));
        // solver_->setHintParam(OsiDoScale,false,OsiHintTry);
        // solver_->setHintParam(OsiDoReducePrint,false,OsiHintTry) ;
        solver_->setHintParam(OsiDoDualInInitial, false, OsiHintTry);
        solver_->initialSolve();
        // solver_->setHintParam(OsiDoScale,saveTakeHint,saveStrength);
        // solver_->setHintParam(OsiDoReducePrint,savePrintHint,OsiHintTry) ;
        // go from all slack now
        specialOptions_ &= ~2;
        if (!solver_->isProvenOptimal()) {
          CoinWarmStartBasis *slack = dynamic_cast< CoinWarmStartBasis * >(solver_->getEmptyWarmStart());
          solver_->setWarmStart(slack);
          delete slack;
#if CBC_FEASIBILITY_INVESTIGATE
          printf(
            "checkSolution infeas! Retrying wihout basis and with primal.\n");
#endif
          solver_->initialSolve();
          // solver_->writeMps("bad");
          if (!solver_->isProvenOptimal() && modifiedTolerances) {
            // Restore
            ClpSimplex *clp = clpContinuousSolver->getModelPtr();
#ifndef CBC_LEAVE_TOLERANCE_ON_CHECK_SOLUTION
            clp->setPrimalTolerance(savePrimalTolerance);
#endif
#ifndef CBC_LEAVE_PERTURBATION_ON_CHECK_SOLUTION
            clp->setPerturbation(savePerturbation);
#endif
#ifndef CBC_LEAVE_SCALING_ON_CHECK_SOLUTION
            if (saveScaling) {
              clp->scaling(saveScaling);
              clpContinuousSolver->setHintParam(OsiDoScale, true, OsiHintTry);
            }
#endif
            solver_->resolve();
          }
#if CBC_FEASIBILITY_INVESTIGATE
          if (!solver_->isProvenOptimal()) {
            printf("checkSolution still infeas!\n");
          }
#endif
        }
        if (solver_->isProvenOptimal()) {
          // double double check
          int numberColumns = solver_->getNumCols();
          const double *solution = solver_->getColSolution();
          const double *columnLower = solver_->getColLower();
          const double *columnUpper = solver_->getColUpper();
          double sumInf = 0.0;
          double tolerance;
          solver_->getDblParam(OsiPrimalTolerance, tolerance);
          for (int i = 0; i < numberColumns; i++) {
            double value = solution[i];
            if (value > columnUpper[i] + tolerance)
              sumInf += value - (columnUpper[i] + tolerance);
            else if (value < columnLower[i] - tolerance)
              sumInf += (columnLower[i] - tolerance) - value;
          }
          static int badTimes = 0;
          char temp[120];
          if (!sumInf) {
            sprintf(temp, "Possible tolerance issue - had to re-solve on final check");
          } else {
            sprintf(temp, "Possible tolerance issue - sum of infeasibilities on final check - %g",
              sumInf);
            cutoff = -0.5 * COIN_DBL_MAX;
          }
          if (!badTimes)
            messageHandler()->message(CBC_GENERAL, messages())
              << temp << CoinMessageEol;
          badTimes++;
        }
      }
      // assert(solver_->isProvenOptimal());
      solver_->setHintParam(OsiDoDualInInitial, saveTakeHint, saveStrength);
      objectiveValue = solver_->isProvenOptimal()
        ? solver_->getObjValue() * solver_->getObjSense()
        : 1.0e50;
    }
    bestSolutionBasis_ = CoinWarmStartBasis();

    /*
          Check that the solution still beats the objective cutoff.

          If it passes, make a copy of the primal variable values and do some
          cleanup and checks:
          + Values of all variables are are within original bounds and values of
          all integer variables are within tolerance of integral.
          + There are no constraint violations.
          There really should be no need for the check against original bounds.
          Perhaps an opportunity for a sanity check?
        */
    if (objectiveValue > cutoff && objectiveValue < cutoff + 1.0e-8 + 1.0e-8 * fabs(cutoff))
      cutoff = objectiveValue; // relax
    if ((solver_->isProvenOptimal() || (specialOptions_ & 4) != 0) && objectiveValue <= cutoff) {
      memcpy(solution, solver_->getColSolution(),
        numberColumns * sizeof(double));
      int iColumn;
#ifndef NDEBUG
      double integerTolerance = getIntegerTolerance();
#endif
#if CBC_FEASIBILITY_INVESTIGATE
      const double *dj = solver_->getReducedCost();
      const double *colLower = saveSolver->getColLower();
      const double *colUpper = saveSolver->getColUpper();
      int nAtLbNatural = 0;
      int nAtUbNatural = 0;
      int nAtLbNaturalZero = 0;
      int nAtUbNaturalZero = 0;
      int nAtLbFixed = 0;
      int nAtUbFixed = 0;
      int nAtOther = 0;
      int nAtOtherNatural = 0;
      int nNotNeeded = 0;
#endif
      for (iColumn = 0; iColumn < numberContinuousColumns; iColumn++) {
        double value = solution[iColumn];
        value = std::max(value, saveLower[iColumn]);
        value = std::min(value, saveUpper[iColumn]);
        if (solver_->isInteger(iColumn)) {
          assert(fabs(value - solution[iColumn]) <= 100.0 * integerTolerance);
#if CBC_FEASIBILITY_INVESTIGATE
          double value2 = floor(value + 0.5);
          if (dj[iColumn] < -1.0e-6) {
            // negative dj
            // assert (value2==colUpper[iColumn]);
            if (saveUpper[iColumn] == colUpper[iColumn]) {
              nAtUbNatural++;
              if (saveLower[iColumn] != colLower[iColumn])
                nNotNeeded++;
            } else if (saveLower[iColumn] == colUpper[iColumn]) {
              nAtLbFixed++;
            } else {
              nAtOther++;
              if (saveLower[iColumn] != colLower[iColumn] && saveUpper[iColumn] != colUpper[iColumn])
                nNotNeeded++;
            }
          } else if (dj[iColumn] > 1.0e-6) {
            // positive dj
            // assert (value2==colLower[iColumn]);
            if (saveLower[iColumn] == colLower[iColumn]) {
              nAtLbNatural++;
              if (saveUpper[iColumn] != colUpper[iColumn])
                nNotNeeded++;
            } else if (saveUpper[iColumn] == colLower[iColumn]) {
              nAtUbFixed++;
            } else {
              nAtOther++;
              if (saveLower[iColumn] != colLower[iColumn] && saveUpper[iColumn] != colUpper[iColumn])
                nNotNeeded++;
            }
          } else {
            // zero dj
            if (value2 == saveUpper[iColumn]) {
              nAtUbNaturalZero++;
              if (saveLower[iColumn] != colLower[iColumn])
                nNotNeeded++;
            } else if (value2 == saveLower[iColumn]) {
              nAtLbNaturalZero++;
            } else {
              nAtOtherNatural++;
              if (saveLower[iColumn] != colLower[iColumn] && saveUpper[iColumn] != colUpper[iColumn])
                nNotNeeded++;
            }
          }
#endif
        }
        solution[iColumn] = value;
      }
#if CBC_FEASIBILITY_INVESTIGATE
      printf(
        "nAtLbNat %d,nAtUbNat %d,nAtLbNatZero %d,nAtUbNatZero %d,nAtLbFixed "
        "%d,nAtUbFixed %d,nAtOther %d,nAtOtherNat %d, useless %d\n",
        nAtLbNatural, nAtUbNatural, nAtLbNaturalZero, nAtUbNaturalZero,
        nAtLbFixed, nAtUbFixed, nAtOther, nAtOtherNatural, nNotNeeded);
      // if (currentNode_)
      // printf(" SOL at depth %d\n",currentNode_->depth());
      // else
      // printf(" SOL at unknown depth\n");
#endif
      if ((specialOptions_ & 16) == 0) {
        double largestInfeasibility = 0.0;
        if (clpContinuousSolver) {
          ClpSimplex *clp = clpContinuousSolver->getModelPtr();
          if ((modifiedTolerances & 1) != 0)
            clp->setPrimalTolerance(savePrimalTolerance);
          assert(savePrimalTolerance);
        }
        double primalTolerance;
        solver_->getDblParam(OsiPrimalTolerance, primalTolerance);
        const double *rowLower = solver_->getRowLower();
        const double *rowUpper = solver_->getRowUpper();
        int numberRows = solver_->getNumRows();
        double *rowActivity = new double[numberRows];
        memset(rowActivity, 0, numberRows * sizeof(double));
        double *rowSum = new double[numberRows];
        memset(rowSum, 0, numberRows * sizeof(double));
        const double *element = solver_->getMatrixByCol()->getElements();
        const int *row = solver_->getMatrixByCol()->getIndices();
        const CoinBigIndex *columnStart = solver_->getMatrixByCol()->getVectorStarts();
        const int *columnLength = solver_->getMatrixByCol()->getVectorLengths();
        double offset;
        solver_->getDblParam(OsiObjOffset, offset);
        double objValue = -offset;
        const double *objective = getObjCoefficients();
        for (int iColumn = 0; iColumn < numberColumns; iColumn++) {
          double value = solution[iColumn];
          objValue += value * objective[iColumn];
          if (value) {
            CoinBigIndex start = columnStart[iColumn];
            CoinBigIndex end = start + columnLength[iColumn];
            for (CoinBigIndex j = start; j < end; j++) {
              int iRow = row[j];
              rowActivity[iRow] += value * element[j];
              rowSum[iRow] += fabs(value * element[j]);
            }
          }
        }
        for (i = 0; i < numberRows; i++) {
#if CBC_FEASIBILITY_INVESTIGATE > 1
          double inf;
          inf = rowLower[i] - rowActivity[i];
          if (inf > primalTolerance)
            printf("Row %d inf %g sum %g %g <= %g <= %g\n", i, inf, rowSum[i],
              rowLower[i], rowActivity[i], rowUpper[i]);
          inf = rowActivity[i] - rowUpper[i];
          if (inf > primalTolerance)
            printf("Row %d inf %g sum %g %g <= %g <= %g\n", i, inf, rowSum[i],
              rowLower[i], rowActivity[i], rowUpper[i]);
#endif
          double infeasibility = std::max(rowActivity[i] - rowUpper[i],
            rowLower[i] - rowActivity[i]);
          // but allow for errors
          double factor = std::max(1.0, rowSum[i] * 1.0e-3);
          if (infeasibility > largestInfeasibility * factor) {
            largestInfeasibility = infeasibility / factor;
            // printf("inf of %g on row %d sum %g scaled %g\n",
            //     infeasibility,i,rowSum[i],largestInfeasibility);
          }
        }
        delete[] rowActivity;
        delete[] rowSum;
#if CBC_FEASIBILITY_INVESTIGATE == 0
        if (handler_->logLevel() > 2) {
#endif
          if (largestInfeasibility > 10.0 * primalTolerance)
            printf("BLargest infeasibility is %g - obj %g (%g)\n",
              largestInfeasibility, objValue, objectiveValue);
          else
            printf("BFeasible (%g) - obj %g %g\n", largestInfeasibility,
              objValue, objectiveValue);
#if CBC_FEASIBILITY_INVESTIGATE == 0
        }
#else
        solver_->writeMpsNative("BFeasible.mps", nullptr, nullptr, 2);
#endif
        // if (fabs(objValue-objectiveValue)>1.0e-7*fabs(objectiveValue)) {
        // printf("Bad obj values\n");
        objectiveValue = objValue;
        //}
#if CBC_FEASIBILITY_INVESTIGATE
        if (largestInfeasibility > 10.0 * primalTolerance)
          printf("XX largest infeasibility is %g\n", largestInfeasibility);
#endif
        if (largestInfeasibility > 200.0 * primalTolerance) {
          handler_->message(CBC_NOTFEAS3, messages_)
            << largestInfeasibility << CoinMessageEol;
          objectiveValue = 1.0e50;
        }
      }
    } else {
      objectiveValue = 1.0e50;
    }
    /*
          Regardless of what we think of the solution, we may need to restore
       the original bounds of the continuous solver. Unfortunately, const'ness
          prevents us from simply reversing the memcpy used to make these
       snapshots.
        */
    if (fixVariables <= 0) {
      for (int iColumn = 0; iColumn < numberColumns; iColumn++) {
        solver_->setColLower(iColumn, saveLower[iColumn]);
        solver_->setColUpper(iColumn, saveUpper[iColumn]);
      }
    }
    delete[] saveLower;
    delete[] saveUpper;

    solver_->setColSolution(saveSolution);
    delete[] saveSolution;
    solver_->setWarmStart(basis);
    delete basis;
    /*
          Restore the usual solver.
        */
    solver_ = saveSolver;
    testSolution_ = save;
    if (modifiedTolerances) {
      // Restore
      ClpSimplex *clp = clpContinuousSolver->getModelPtr();
#ifndef CBC_LEAVE_TOLERANCE_ON_CHECK_SOLUTION
      clp->setPrimalTolerance(savePrimalTolerance);
#endif
#ifndef CBC_LEAVE_PERTURBATION_ON_CHECK_SOLUTION
      clp->setPerturbation(savePerturbation);
#endif
#ifndef CBC_LEAVE_SCALING_ON_CHECK_SOLUTION
      if (saveScaling) {
        clp->scaling(saveScaling);
        clpContinuousSolver->setHintParam(OsiDoScale, true, OsiHintTry);
      }
#endif
#ifndef CBC_LEAVE_CRUNCH_ON_CHECK_SOLUTION
      clpContinuousSolver->setSpecialOptions(saveSpecialOptions);
#endif
    }
    return objectiveValue;
  } else {
    // Outer approximation or similar
    // If this is true then the solution comes from the nlp we don't need to
    // resolve the same nlp with ipopt
    // solverCharacteristics_->setSolver(solver_);
    bool solutionComesFromNlp = solverCharacteristics_->bestObjectiveValue() < cutoff;
    double objectiveValue;
    int numberColumns = solver_->getNumCols();
    double *saveLower = nullptr;
    double *saveUpper = nullptr;

    if (!solutionComesFromNlp) { // Otherwise solution already comes from ipopt
                                 // and cuts are known
      if (fixVariables > 0) { // Will temporarily fix all integer valued var
        // save original bounds
        saveUpper = new double[numberColumns];
        saveLower = new double[numberColumns];
        memcpy(saveUpper, solver_->getColUpper(),
          numberColumns * sizeof(double));
        memcpy(saveLower, solver_->getColLower(),
          numberColumns * sizeof(double));
        // in any case solution should be already loaded into solver_
        /*
                  Run through the objects and use feasibleRegion() to set
           variable bounds so as to fix the variables specified in the objects
           at their value in this solution. Since the object list contains (at
           least) one object for every integer variable, this has the effect of
           fixing all integer variables.
                */
        const double *save = testSolution_;
        testSolution_ = solution;
        // point to useful information
        OsiBranchingInformation usefulInfo = usefulInformation();
        for (int i = 0; i < numberObjects_; i++)
          object_[i]->feasibleRegion(solver_, &usefulInfo);
        testSolution_ = save;
        resolve(solver_);
      }

      /*
              Now step through the cut generators and see if any of them are
         flagged to run when a new solution is discovered. Only global cuts are
         useful. (The solution being evaluated may not correspond to the current
         location in the search tree --- discovered by heuristic, for example.)
            */
      OsiCuts theseCuts;
      int i;
      int lastNumberCuts = 0;
      // reset probing info
      // if (probingInfo_)
      // probingInfo_->initializeFixing();
      for (i = 0; i < numberCutGenerators_; i++) {
        if (generator_[i]->atSolution()) {
          generator_[i]->generateCuts(theseCuts, 1, solver_, nullptr);
          int numberCuts = theseCuts.sizeRowCuts();
          for (int j = lastNumberCuts; j < numberCuts; j++) {
            const OsiRowCut *thisCut = theseCuts.rowCutPtr(j);
            if (thisCut->globallyValid()) {
              //           if ((specialOptions_&1)!=0)
              //           {
              //             /* As these are global cuts -
              //             a) Always get debugger object
              // b) Not fatal error to cutoff optimal (if we have just got
              // optimal)
              // */
              //             const OsiRowCutDebugger *debugger =
              //             solver_->getRowCutDebuggerAlways() ; if (debugger)
              //             {
              //               if(debugger->invalidCut(*thisCut))
              //                 printf("ZZZZ Global cut - cuts off optimal
              //                 solution!\n");
              //             }
              //           }
              // add to global list
              OsiRowCut newCut(*thisCut);
              newCut.setGloballyValid(true);
              newCut.mutableRow().setTestForDuplicateIndex(false);
              globalCuts_.addCutIfNotDuplicate(newCut);
            } else {
              // obviously wrong
              if (handler_->logLevel() > 1)
                printf("Cut generator %s set to run on new solution but NOT "
                       "globally valid!!\n",
                  generator_[i]->cutGeneratorName());
            }
          }
        }
      }
      //   int numberCuts = theseCuts.sizeColCuts();
      //   for (i=0;i<numberCuts;i++) {
      //     const OsiColCut * thisCut = theseCuts.colCutPtr(i);
      //     if (thisCut->globallyValid()) {
      //       // add to global list
      //       globalCuts_.insert(*thisCut);
      //     }
      //   }
      // have to retrieve the solution and its value from the nlp
    }
    double newObjectiveValue = cutoff;
    if (solverCharacteristics_->solution(
          newObjectiveValue, const_cast< double * >(solution), numberColumns)) {
      objectiveValue = newObjectiveValue;
    } else {
      objectiveValue = 2e50;
    }
    if (!solutionComesFromNlp && fixVariables > 0) {
      for (int iColumn = 0; iColumn < numberColumns; iColumn++) {
        solver_->setColLower(iColumn, saveLower[iColumn]);
        solver_->setColUpper(iColumn, saveUpper[iColumn]);
      }
      delete[] saveLower;
      delete[] saveUpper;
      solver_->resolve();
    }
    // If the variables were fixed the cutting plane procedure may have believed
    // that the node could be fathomed re-establish truth.- should do no harm for
    // non nlp
    if (!solutionComesFromNlp && fixVariables > 0)
      solverCharacteristics_->setMipBound(-COIN_DBL_MAX);
    return objectiveValue;
  }
}

/*
  Call this routine from anywhere when a solution is found. The solution
  vector is assumed to contain one value for each structural variable.

  The first action is to run checkSolution() to confirm the objective and
  feasibility. If this check causes the solution to be rejected, we're done.
  If fixVariables = true, the variable bounds held by the continuous solver
  will be left fixed to the values in the solution; otherwise they are
  restored to the original values.

  If the solution is accepted, install it as the best solution.

  The routine also contains a hook to run any cut generators that are flagged
  to run when a new solution is discovered. There's a potential hazard because
  the cut generators see the continuous solver >after< possible restoration of
  original bounds (which may well invalidate the solution).
*/

void CbcModel::setBestSolution(CBC_Message how, double &objectiveValue,
  const double *solutionIn, int fixVariables)

{

  double *solution = CoinCopyOfArray(solutionIn, solver_->getNumCols());
  // allow for fathoming
  int numberNodes = numberNodes_+numberExtraNodes_;
  OsiSolverInterface *saveContinuousSolver = nullptr;
  if ((moreSpecialOptions2_ & 65536) != 0) {
    // May need cuts that are there
    saveContinuousSolver = continuousSolver_;
    continuousSolver_ = solver_->clone();
  }
  if (!solverCharacteristics_->solutionAddsCuts()) {
    // Can trust solution
    double cutoff = getCutoff();
    if (cutoff < 1.0e30)
      cutoff = std::min(cutoff, bestObjective_);

    /*
          Double check the solution to catch pretenders.
        */
    double saveObjectiveValue = objectiveValue;
    // save basis
    CoinWarmStartBasis *basis = dynamic_cast< CoinWarmStartBasis * >(solver_->getWarmStart());
    assert(basis != nullptr);
    // Diagnostic timing: checkSolution() below re-fixes the integer
    // variables and resolves the LP to double-check the final solution.
    // This runs *after* the CBC_END_GOOD/CBC_END "Stopped"/"Optimal" summary
    // message has already been printed (that message is emitted just above,
    // in the caller, via a message hook -- it does not mean branchAndBound()
    // is done), and on large/degenerate models this resolve can itself take
    // a very long time with no other visibility. Print it whenever it's
    // non-trivial so a silent multi-hundred-second tail after "Stopped"
    // doesn't look identical to an external watchdog kill with no cause.
    double checkSol1Start = CoinWallclockTime();
    objectiveValue = checkSolution(cutoff, solution, fixVariables, objectiveValue);
    double checkSol1Elapsed = CoinWallclockTime() - checkSol1Start;
    if (messageHandler()->logLevel() >= 1 && checkSol1Elapsed > 1.0) {
      printf("  setBestSolution: first checkSolution() resolve took %.2fs\n",
        checkSol1Elapsed);
      fflush(stdout);
    }
    if (cutoff > 1.0e40 && objectiveValue < 1.0e10)
      saveObjectiveValue = objectiveValue; // take anyway
    if (saveObjectiveValue + 1.0e-3 + 1.0e-7 * fabs(saveObjectiveValue) < objectiveValue) {
#if CBC_FEASIBILITY_INVESTIGATE
      printf("First try at solution had objective %.16g, rechecked as %.16g\n",
        saveObjectiveValue, objectiveValue);
#endif
      // try again with basic variables with original bounds
      // save basis
      CoinWarmStartBasis *basis2 = dynamic_cast< CoinWarmStartBasis * >(solver_->getWarmStart());
      assert(basis2 != nullptr);
      solver_->setWarmStart(basis);
      int numberColumns = solver_->getNumCols();
      double *solution2 = CoinCopyOfArray(solutionIn, numberColumns);
      double objectiveValue2 = saveObjectiveValue;
      double checkSol2Start = CoinWallclockTime();
      objectiveValue2 = checkSolution(cutoff, solution2, -1, objectiveValue2);
      double checkSol2Elapsed = CoinWallclockTime() - checkSol2Start;
      if (messageHandler()->logLevel() >= 1 && checkSol2Elapsed > 1.0) {
        printf("  setBestSolution: second (relaxed) checkSolution() resolve took %.2fs\n",
          checkSol2Elapsed);
        fflush(stdout);
      }
#if CBC_FEASIBILITY_INVESTIGATE
      printf("Relaxed second try had objective of %.16g\n", objectiveValue2);
#endif
      if (objectiveValue2 + 1.0e-7 < objectiveValue) {
        // Now check tolerances
        double integerTolerance = dblParam_[CbcIntegerTolerance];
        double tolerance;
        solver_->getDblParam(OsiPrimalTolerance, tolerance);
        double largestAway = 0.0;
        int iAway = -1;
        double largestInfeasibility = tolerance;
#if CBC_FEASIBILITY_INVESTIGATE
        int iInfeas = -1;
#endif
        const double *columnLower = continuousSolver_->getColLower();
        const double *columnUpper = continuousSolver_->getColUpper();
        int i;
        for (i = 0; i < numberColumns; i++) {
          double value = solution2[i];
          if (value > columnUpper[i] + largestInfeasibility) {
#if CBC_FEASIBILITY_INVESTIGATE
            iInfeas = i;
#endif
            largestInfeasibility = value - columnUpper[i];
          } else if (value < columnLower[i] - largestInfeasibility) {
#if CBC_FEASIBILITY_INVESTIGATE
            iInfeas = i;
#endif
            largestInfeasibility = columnLower[i] - value;
          }
        }
        for (i = 0; i < numberObjects_; i++) {
          CbcSimpleInteger *obj = dynamic_cast< CbcSimpleInteger * >(object_[i]);
          if (obj) {
            int iColumn = obj->columnNumber();
            double value = solution2[iColumn];
            value = fabs(floor(value + 0.5) - value);
            if (value > largestAway) {
              iAway = iColumn;
              largestAway = value;
            }
          }
        }
#if CBC_FEASIBILITY_INVESTIGATE
        if (iInfeas >= 0)
          printf("Largest infeasibility of %g on column %d - tolerance %g\n",
            largestInfeasibility, iInfeas, tolerance);
#endif
        if (largestAway > integerTolerance) {
          handler_->message(CBC_RELAXED1, messages_)
            << trueObjValue(objectiveValue2) << iAway << largestAway << integerTolerance
            << CoinMessageEol;
        } else {
          handler_->message(CBC_RELAXED2, messages_)
            << trueObjValue(objectiveValue2) << integerTolerance << CoinMessageEol;
          // take
          CoinCopyN(solution2, numberColumns, solution);
          objectiveValue = objectiveValue2;
        }
      } else if (!parentModel_) {
        // not good
        messageHandler()->message(CBC_FPUMP2, messages())
          << "On closer inspection - solution discarded" << CoinMessageEol;
      }
      delete[] solution2;
      solver_->setWarmStart(basis2);
      delete basis2;
    }
    delete basis;
    if (objectiveValue > cutoff && objectiveValue < cutoff + 1.0e-8 + 1.0e-8 * fabs(cutoff))
      cutoff = objectiveValue; // relax
    CbcEventHandler::CbcAction action = dealWithEventHandler(
      CbcEventHandler::beforeSolution2, objectiveValue, solution);
    if (action == CbcEventHandler::killSolution) {
      // Pretend solution never happened
      objectiveValue = cutoff + 1.0e30;
    }
    /* Both lazy-constraint screens below -- this integrality check and
       reallyValid()'s regeneration of the atSolution() generators -- read
       solver_->getColSolution(), so they judge whatever vector the solver
       happens to be holding rather than the candidate actually being
       evaluated. Those coincide on the paths through the search: a node LP that
       came out integral, or the end-of-search confirm gate once
       atSolutionSolver_ has swapped in the solver saved when the incumbent was
       found.

       They do not coincide when a solution arrives from outside the search. A
       MIPStart is applied by CbcSolver *before* branchAndBound() sets the 65536
       flag, so saveBestSolution() never armed atSolutionSolver_ for it and the
       confirm gate leaves solver_ on the root LP -- which the incumbent's own
       cutoff has usually just made fractional. Every lazy constraint then reads
       as violated, and because objectiveValue is bound by reference to
       bestObjective_ the rejection writes cutoff + 1.0e30 straight into it. So
       a model with a perfectly good proven optimum answers isProvenOptimal()
       false and isProvenInfeasible() true, returning 1.8e308 as its objective:
       not a worse answer but a wrong one, with no diagnostic.

       Install the candidate for the duration of the screens so they judge what
       they are meant to judge. Where the invariant already held this writes
       back the values it just read, so no working path changes. */
    double *saveScreenSolution = nullptr;
    /* Installing the candidate has one side effect to undo afterwards:
       OsiClpSolverInterface::setColSolution() also sets lastAlgorithm_ = 999
       ("can't guarantee optimal basis"), and basisIsAvailable() is exactly
       lastAlgorithm_ == 1 || == 2. Before this block existed nothing here
       touched that flag, so leaving it at 999 on exit would newly suppress
       every needsOptimalBasis() generator for the rest of the pass -- the
       gates in solveWithCuts() and CbcThread read it, and no resolve()
       necessarily intervenes. Restore it once the original column values are
       back, so nothing outside can tell the vector was ever swapped.

       Deliberately *not* restored around the install: inside the screens the
       column values really are inconsistent with the basis, so a generator
       that needs an optimal basis should skip rather than derive tableau cuts
       from a mismatched pair -- reallyValid() promotes what it returns to
       globally valid. No generator registered atSolution() currently reports
       needsOptimalBasis() (CglStored, which backs the C interface's lazy
       constraints, inherits false), so this costs nothing today and stays
       conservative if one ever does. */
    int saveScreenAlgorithm = -1;
    OsiClpSolverInterface *screenClpSolver = nullptr;
    if ((moreSpecialOptions2_ & 65536) != 0) {
      saveScreenSolution = CoinCopyOfArray(solver_->getColSolution(),
        solver_->getNumCols());
      screenClpSolver = dynamic_cast< OsiClpSolverInterface * >(solver_);
      if (screenClpSolver)
        saveScreenAlgorithm = screenClpSolver->lastAlgorithm();
      solver_->setColSolution(solution);
      const double *colsol = solver_->getColSolution();
      for (int i = 0; i < numberIntegers_; i++) {
        int iColumn = integerVariable_[i];
        double value = colsol[iColumn];
        double nearest = floor(value + 0.5);
        if (fabs(value - nearest) > 1.0e-4) {
          // printf("bad value of %g at %d\n",value,iColumn);
          // Pretend solution never happened
          objectiveValue = cutoff + 1.0e30;
          break;
        }
      }
    }
    /*
      Now step through the cut generators and see if any of them are flagged to
      run when a new solution is discovered. Only global cuts are useful. (The
      solution being evaluated may not correspond to the current location in the
      search tree --- discovered by heuristic, for example.)
    */
    if (!reallyValid() && objectiveValue < 1.0e20) {
      // Don't take
      objectiveValue = cutoff + 1.0e30;
    }
    if (saveScreenSolution) {
      solver_->setColSolution(saveScreenSolution);
      if (screenClpSolver)
        screenClpSolver->setLastAlgorithm(saveScreenAlgorithm);
      delete[] saveScreenSolution;
    }
    if (objectiveValue > cutoff || objectiveValue > 1.0e30) {
      if (objectiveValue > 1.0e30)
        handler_->message(CBC_NOTFEAS1, messages_) << CoinMessageEol;
      else
        handler_->message(CBC_NOTFEAS2, messages_)
          << trueObjValue(objectiveValue) << trueObjValue(cutoff) << CoinMessageEol;
    } else if (objectiveValue < bestObjective_) {
      /*
              We have a winner. Install it as the new incumbent.
              Bump the objective cutoff value and solution counts. Give the user
         the good news.
            */
      specialOptions_ |= 256; // mark as full cut scan should be done
      saveBestSolution(solution, objectiveValue);
      writeProgressCsv((how == CBC_ROUNDING && lastHeuristic_) ? lastHeuristic_->heuristicName() : "tree");
#ifdef CHECK_KNOWN_SOLUTION
      // Diagnostic: whenever a new incumbent is accepted, log its source
      // (how: CBC_SOLUTION/CBC_SOLUTION2/CBC_ROUNDING/...), objective, node
      // count, and -- if a reference/known solution is available -- the
      // columns where the accepted solution differs from it, so we can
      // pinpoint exactly which accepted incumbent first reports the wrong
      // objective and trace it back to whichever heuristic/search step
      // produced it.
      if ((specialOptions_ & 1) != 0) {
        printf("[incumbent] how=%d obj=%.10g nodes=%d iters=%d%s%s\n",
          (int)how, objectiveValue, numberNodes, numberIterations_,
          (how == CBC_ROUNDING && lastHeuristic_) ? " heuristic=" : "",
          (how == CBC_ROUNDING && lastHeuristic_) ? lastHeuristic_->heuristicName() : "");
        OsiRowCutDebugger *debuggerIncumbent = solver_->getRowCutDebuggerAlways();
        if (debuggerIncumbent) {
          const double *knownSolIncumbent = debuggerIncumbent->optimalSolution();
          int numberColumnsIncumbent = solver_->getNumCols();
          int nDiff = 0;
          for (int jc = 0; jc < numberColumnsIncumbent; jc++) {
            if (fabs(solution[jc] - knownSolIncumbent[jc]) > 1.0e-6) {
              if (nDiff < 30)
                printf("[incumbent]   col %d (%s) accepted=%.10g known=%.10g\n",
                  jc, solver_->getColName(jc).c_str(), solution[jc], knownSolIncumbent[jc]);
              nDiff++;
            }
          }
          printf("[incumbent]   total columns differing from known solution: %d\n", nDiff);
        }
      }
#endif
      // #define SEE_HOW_MANY
#ifdef SEE_HOW_MANY
      {
        const double *dj = solver_->getReducedCost();
        const double *lower = solver_->getColLower();
        const double *upper = solver_->getColUpper();
        const double *lowerC = continuousSolver_->getColLower();
        const double *upperC = continuousSolver_->getColUpper();
        int nTotallyFixed = 0;
        int nTotallyFixedBut = 0;
        int nPartiallyFixed = 0;
        int nPartiallyFixedBut = 0;
        int nUntouched = 0;
        for (int i = 0; i < numberIntegers_; i++) {
          int iColumn = integerVariable_[i];
          if (lower[iColumn] == lowerC[iColumn] && upper[iColumn] == upperC[iColumn]) {
            nUntouched++;
          } else if (lower[iColumn] == upper[iColumn]) {
            if ((lower[iColumn] == lowerC[iColumn] && dj[iColumn] > 1.0e-5) || (upper[iColumn] == upperC[iColumn] && dj[iColumn] < -1.0e-5))
              nTotallyFixedBut++;
            else
              nTotallyFixed++;
          } else {
            if ((lower[iColumn] == lowerC[iColumn] && dj[iColumn] > 1.0e-5) || (upper[iColumn] == upperC[iColumn] && dj[iColumn] < -1.0e-5))
              nPartiallyFixedBut++;
            else
              nPartiallyFixed++;
          }
        }
        printf("At solution nTotallyFixed %d , nTotallyFixedBut %d ,\
nPartiallyFixed %d , nPartiallyFixedBut %d , nUntouched %d\n",
          nTotallyFixed, nTotallyFixedBut, nPartiallyFixed,
          nPartiallyFixedBut, nUntouched);
      }
#endif
      // bestObjective_ = objectiveValue;
      // int numberColumns = solver_->getNumCols();
      // if (!bestSolution_)
      // bestSolution_ = new double[numberColumns];
      // CoinCopyN(solution,numberColumns,bestSolution_);

      cutoff = bestObjective_ - dblParam_[CbcCutoffIncrement];
      // But allow for rounding errors
      if (dblParam_[CbcCutoffIncrement] == 1e-4) {
#if CBC_FEASIBILITY_INVESTIGATE
        if (saveObjectiveValue + 1.0e-7 < bestObjective_)
          printf(
            "First try at solution had objective %.16g, rechecked as %.16g\n",
            saveObjectiveValue, bestObjective_);
#endif
        saveObjectiveValue = std::max(saveObjectiveValue,
          bestObjective_ - 0.0000001 * fabs(bestObjective_));
        cutoff = std::min(bestObjective_, saveObjectiveValue) - 1.0e-5;
        if (fabs(cutoff + 1.0e-5 - floor(cutoff + 0.5)) < 1.0e-8)
          cutoff -= 2.0e-5;
      }
      if (!parentModel_ && (moreSpecialOptions2_ & 2) != 0) {
        // put back objective
        solver_->setObjective(continuousSolver_->getObjCoefficients());
        double offset;
        continuousSolver_->getDblParam(OsiObjOffset, offset);
        solver_->setDblParam(OsiObjOffset, offset);
        moreSpecialOptions2_ &= ~2;
      }
      // This is not correct - that way cutoff can go up if maximization
      double direction = !modelFlipped() ? solver_->getObjSense() : 1.0;
      cutoff += 0.001; // relax
      setCutoff(cutoff * direction);
      // change cutoff as constraint if wanted
      if (cutoffRowNumber_ >= 0) {
        if (solver_->getNumRows() > cutoffRowNumber_) {
          double offset;
          solver_->getDblParam(OsiObjOffset, offset);
          solver_->setRowUpper(cutoffRowNumber_, cutoff + offset);
        }
      }

      if (how == CBC_ROUNDING)
        numberHeuristicSolutions_++;
      numberSolutions_++;
      if (!masterThread_)
        incumbentCount_++;
      handler_->clearBuffer();
      // In multi-threaded search, tree_ may alias the shared base model's
      // tree (see CbcThread.cpp's "tree_ = baseModel->tree_"), which the
      // master thread concurrently pushes to under lockThread()/
      // unlockThread() (see CbcModel::moveToModel()). Reading its size()
      // here for the solution-found message, without the same lock, is a
      // data race (found by ThreadSanitizer) -- so take the lock (a no-op
      // when not multi-threaded) around the read.
      lockThread();
      int treeSize = tree_->size();
      unlockThread();
      if (how != CBC_ROUNDING) {
        handler_->message(how, messages_)
          << trueBestObjValue() << numberIterations_ << numberNodes
	  << currentDepth_ << treeSize
          << getCurrentSeconds() << CoinMessageEol;
        dealWithEventHandler(CbcEventHandler::solution, objectiveValue,
          solution);
      } else {
        const char *name;
        if (lastHeuristic_)
          name = lastHeuristic_->heuristicName();
        else
          name = "Reduced search";
        handler_->message(CBC_ROUNDING, messages_)
          << trueBestObjValue() << name << numberIterations_ << numberNodes
	  << currentDepth_ << treeSize
          << getCurrentSeconds() << CoinMessageEol;
        dealWithEventHandler(CbcEventHandler::heuristicSolution, objectiveValue,
          solution);
      }
    }
  } else {
    // Outer approximation or similar
    double cutoff = getCutoff();

    /*
          Double check the solution to catch pretenders.
        */

    int numberRowBefore = solver_->getNumRows();
    int numberColBefore = solver_->getNumCols();
    double *saveColSol = nullptr;

    CoinWarmStart *saveWs = nullptr;
    // if(how!=CBC_SOLUTION) return;
    if (how == CBC_ROUNDING) // We don't want to make any change to solver_
    // take a snapshot of current state
    {
      // save solution
      saveColSol = new double[numberColBefore];
      CoinCopyN(solver_->getColSolution(), numberColBefore, saveColSol);
      // save warm start
      saveWs = solver_->getWarmStart();
    }

    // run check solution this will eventually generate cuts
    // if in strongBranching or heuristic will do only one cut generation
    // iteration
    // by fixing variables.
    if (!fixVariables && ((how == CBC_ROUNDING) || (how == CBC_STRONGSOL)))
      fixVariables = 1;
    double *candidate = new double[numberColBefore];
    CoinCopyN(solution, numberColBefore, candidate);
    objectiveValue = checkSolution(cutoff, candidate, fixVariables, objectiveValue);

    // If it was an heuristic solution we have to clean up the solver
    if (how == CBC_ROUNDING) {
      // delete the cuts
      int currentNumberRowCuts = solver_->getNumRows() - numberRowBefore;
      int currentNumberColCuts = solver_->getNumCols() - numberColBefore;
      if (std::max(currentNumberColCuts, currentNumberRowCuts) > 0) {
        int *which = new int[std::max(currentNumberColCuts, currentNumberRowCuts)];
        if (currentNumberRowCuts) {
          for (int i = 0; i < currentNumberRowCuts; i++)
            which[i] = i + numberRowBefore;

          solver_->deleteRows(currentNumberRowCuts, which);
        }
        if (currentNumberColCuts) {
          for (int i = 0; i < currentNumberColCuts; i++)
            which[i] = i + numberColBefore;
          solver_->deleteCols(currentNumberColCuts, which);
        }
        delete[] which;
      }
      // Reset solution and warm start info
      solver_->setColSolution(saveColSol);
      solver_->setWarmStart(saveWs);
      delete[] saveColSol;
      delete saveWs;
    }

    if (objectiveValue > cutoff) {
      // message only for solution
      if (how == CBC_SOLUTION) {
        if (!solverCharacteristics_->solutionAddsCuts()) {
          if (objectiveValue > 1.0e30)
            handler_->message(CBC_NOTFEAS1, messages_) << CoinMessageEol;
          else
            handler_->message(CBC_NOTFEAS2, messages_)
              << trueObjValue(objectiveValue) << cutoff << CoinMessageEol;
        }
      }
    } else {
      /*
              We have a winner. Install it as the new incumbent.
              Bump the objective cutoff value and solution counts. Give the user
         the good news. NB - Not all of this if from solve with cuts
            */
      saveBestSolution(candidate, objectiveValue);
      // bestObjective_ = objectiveValue;
      // int numberColumns = solver_->getNumCols();
      // if (!bestSolution_)
      // bestSolution_ = new double[numberColumns];
      // CoinCopyN(candidate,numberColumns,bestSolution_);

      // don't update if from solveWithCuts
      if (!masterThread_)
        incumbentCount_++;
      if (how != CBC_SOLUTION2) {
        if (how == CBC_ROUNDING)
          numberHeuristicSolutions_++;
        cutoff = bestObjective_ - dblParam_[CbcCutoffIncrement];
        // This is not correct - that way cutoff can go up if maximization
        // double direction = solver_->getObjSenseInCbc();
        // setCutoff(cutoff*direction);
        setCutoff(cutoff);
        // change cutoff as constraint if wanted
        if (cutoffRowNumber_ >= 0) {
          if (solver_->getNumRows() > cutoffRowNumber_) {
            double offset;
            solver_->getDblParam(OsiObjOffset, offset);
            solver_->setRowUpper(cutoffRowNumber_, cutoff + offset);
          }
        }

        numberSolutions_++;
	

        if (how != CBC_ROUNDING) {
          handler_->message(how, messages_)
            << trueBestObjValue() << numberIterations_ << numberNodes
            << getCurrentSeconds() << CoinMessageEol;
        } else {
          assert(lastHeuristic_);
          const char *name = lastHeuristic_->heuristicName();
          // See the lockThread()/unlockThread() comment above (first
          // tree_->size() use in this function) -- same shared-tree data
          // race applies here.
          lockThread();
          int treeSize = tree_->size();
          unlockThread();
          handler_->message(CBC_ROUNDING, messages_)
            << trueBestObjValue() << name << numberIterations_ << numberNodes
	    << currentDepth_ << treeSize
            << getCurrentSeconds() << CoinMessageEol;
        }
      }
    }
    delete[] candidate;
  }
  delete[] solution;
  if (saveContinuousSolver) {
    /* Restore the real continuousSolver_, but first carry back the one lasting
       effect the temporary clone was supposed to have. With fixVariables > 0
       checkSolution() deliberately leaves the integer variables *fixed* at
       their solution values in continuousSolver_ and does not undo that (see
       the "if (fixVariables <= 0)" bound restore there) -- callers rely on it.
       Both end-of-search confirm gates (the "solution found in strong
       branching"/fathoming path and the main one after the tree is done) call
       setBestSolution(CBC_END_SOLUTION, bestObjective_, bestSolution_, 1) and
       then continuousSolver_->resolve(), whose result becomes the published
       solver_ -- i.e. the answer the outside world reads. That resolve is only
       the intended "re-optimise the continuous variables at this integer
       solution" if the integer bounds are still fixed.
       With lazy constraints the fixing landed on the clone, so deleting the
       clone here threw it away and left continuousSolver_ at its original
       bounds. The resolve then returned the *root LP relaxation* instead, and
       that became the reported objective and solution: a maximisation with two
       binaries under x + y <= 1.5 published obj 1.5 at x = 0.5, y = 1 (or, with
       INT_PARAM_ROUND_INT_VARS on, the rounded and outright infeasible
       x = y = 1) while the search itself had correctly proven the optimum to be
       1 at x = 0, y = 1 -- and isProvenOptimal() was true throughout.
       Carrying the fixing across makes the clone's presence invisible to
       callers, which is all it was ever meant to be: it exists only so the
       candidate is screened against a solver that still holds the cuts
       generated during the search (see where it is taken, above).
       Only the integer columns are copied, not every bound. The clone starts
       from solver_, whose bounds may have been tightened during the search
       (root reduced-cost fixing and the like), and propagating those to the
       continuous columns would make this path tighter than the ordinary one --
       where checkSolution() works on continuousSolver_ itself and so leaves
       original continuous bounds plus fixed integers. This reproduces exactly
       that state. */
    if (fixVariables > 0
      && continuousSolver_->getNumCols() == saveContinuousSolver->getNumCols()) {
      const double *clonedLower = continuousSolver_->getColLower();
      const double *clonedUpper = continuousSolver_->getColUpper();
      for (int i = 0; i < numberIntegers_; i++) {
        int iColumn = integerVariable_[i];
        saveContinuousSolver->setColLower(iColumn, clonedLower[iColumn]);
        saveContinuousSolver->setColUpper(iColumn, clonedUpper[iColumn]);
      }
    }
    delete continuousSolver_;
    continuousSolver_ = saveContinuousSolver;
  }
  return;
}
// Deals with event handler and solution
CbcEventHandler::CbcAction
CbcModel::dealWithEventHandler(CbcEventHandler::CbcEvent event, double objValue,
  const double *solution)
{
  CbcEventHandler *eventHandler = getEventHandler();
  if (eventHandler && solution) {
    // Temporarily put in best
    double saveObj = bestObjective_;
    int numberColumns = solver_->getNumCols();
    double *saveSol = CoinCopyOfArray(bestSolution_, numberColumns);
    if (!saveSol)
      bestSolution_ = new double[numberColumns];
    bestObjective_ = objValue;
    memcpy(bestSolution_, solution, numberColumns * sizeof(double));
    CbcEventHandler::CbcAction action = eventHandler->event(event);
    bestObjective_ = saveObj;
    if (saveSol) {
      memcpy(bestSolution_, saveSol, numberColumns * sizeof(double));
      delete[] saveSol;
    } else {
      delete[] bestSolution_;
      bestSolution_ = nullptr;
    }
    return action;
  } else {
    if (event == CbcEventHandler::endSearch && eventHandler) {
      // set useful information as normal output may
      // not appear (owing to timing)
      CbcBnBOutput *handler = eventHandler->getOutputHandler();
      if (handler) {
        handler->onStrongStats(strongInfo_[0], numberStrongIterations_,
          strongInfo_[2], strongInfo_[1]);
        handler->onOtherStats2(maximumDepthActual_, numberDJFixed_,
          numberFathoms_, numberExtraNodes_, numberExtraIterations_);
      }
    }
    return CbcEventHandler::noAction;
  }
}

/* Test the current solution for feasibility.

   Calculate the number of standard integer infeasibilities, then scan the
   remaining objects to see if any of them report infeasibilities.

   Currently (2003.08) the only object besides SimpleInteger is Clique, hence
   the comments about `odd ones' infeasibilities.
*/
bool CbcModel::feasibleSolution(int &numberIntegerInfeasibilities,
  int &numberObjectInfeasibilities) const
{
  int numberUnsatisfied = 0;
  // double sumUnsatisfied=0.0;
  int j;
  // Point to current solution
  const double *save = testSolution_;
  // Safe as will be const inside infeasibility()
  testSolution_ = solver_->getColSolution();
  // Put current solution in safe place
  // memcpy(currentSolution_,solver_->getColSolution(),
  // solver_->getNumCols()*sizeof(double));
  // point to useful information
  OsiBranchingInformation usefulInfo = usefulInformation();
#define SIMPLE_INTEGER
#ifdef SIMPLE_INTEGER
  const double *solution = usefulInfo.solution_;
  const double *lower = usefulInfo.lower_;
  const double *upper = usefulInfo.upper_;
  double tolerance = usefulInfo.integerTolerance_;
#endif
  for (j = 0; j < numberIntegers_; j++) {
#ifndef SIMPLE_INTEGER
    const OsiObject *object = object_[j];
    double infeasibility = object->checkInfeasibility(&usefulInfo);
    if (infeasibility) {
      assert(infeasibility > 0);
      numberUnsatisfied++;
      // sumUnsatisfied += infeasibility;
    }
#else
    int iColumn = integerVariable_[j];
    double value = solution[iColumn];
    value = std::max(value, lower[iColumn]);
    value = std::min(value, upper[iColumn]);
    double nearest = floor(value + 0.5);
    if (fabs(value - nearest) > tolerance) {
      numberUnsatisfied++;
    }
#endif
  }
  numberIntegerInfeasibilities = numberUnsatisfied;
  for (; j < numberObjects_; j++) {
    const OsiObject *object = object_[j];
    double infeasibility = object->checkInfeasibility(&usefulInfo);
    if (infeasibility) {
      assert(infeasibility > 0);
      numberUnsatisfied++;
      // sumUnsatisfied += infeasibility;
    }
  }
  // and restore
  testSolution_ = save;
  numberObjectInfeasibilities = numberUnsatisfied - numberIntegerInfeasibilities;
  return (!numberUnsatisfied);
}

/* For all vubs see if we can tighten bounds by solving Lp's
   type - 0 just vubs
   1 all (could be very slow)
   -1 just vubs where variable away from bound
   Returns false if not feasible
*/
bool CbcModel::tightenVubs(int type, bool allowMultipleBinary,
  double useCutoff)
{

  CoinPackedMatrix matrixByRow(*solver_->getMatrixByRow());
  int numberRows = solver_->getNumRows();
  int numberColumns = solver_->getNumCols();

  int iRow, iColumn;

  // Row copy
  // const double * elementByRow = matrixByRow.getElements();
  const int *column = matrixByRow.getIndices();
  const CoinBigIndex *rowStart = matrixByRow.getVectorStarts();
  const int *rowLength = matrixByRow.getVectorLengths();

  const double *colUpper = solver_->getColUpper();
  const double *colLower = solver_->getColLower();
  // const double * rowUpper = solver_->getRowUpper();
  // const double * rowLower = solver_->getRowLower();

  const double *objective = solver_->getObjCoefficients();
  // double direction = solver_->getObjSenseInCbc();
  const double *colsol = solver_->getColSolution();

  int numberVub = 0;
  int *continuous = new int[numberColumns];
  if (type >= 0) {
    double *sort = new double[numberColumns];
    for (iRow = 0; iRow < numberRows; iRow++) {
      CoinBigIndex j;
      int numberBinary = 0;
      int numberUnsatisfiedBinary = 0;
      int numberContinuous = 0;
      int iCont = -1;
      double weight = 1.0e30;
      for (j = rowStart[iRow]; j < rowStart[iRow] + rowLength[iRow]; j++) {
        int iColumn = column[j];
        if (colUpper[iColumn] - colLower[iColumn] > 1.0e-8) {
          if (solver_->isFreeBinary(iColumn)) {
            numberBinary++;
            /* For sort I make naive assumption:
                           x - a * delta <=0 or
                           -x + a * delta >= 0
                        */
            if (colsol[iColumn] > colLower[iColumn] + 1.0e-6 && colsol[iColumn] < colUpper[iColumn] - 1.0e-6) {
              numberUnsatisfiedBinary++;
              weight = std::min(weight, fabs(objective[iColumn]));
            }
          } else {
            numberContinuous++;
            iCont = iColumn;
          }
        }
      }
      if (numberContinuous == 1 && numberBinary) {
        if (numberBinary == 1 || allowMultipleBinary) {
          // treat as vub
          if (!numberUnsatisfiedBinary)
            weight = -1.0; // at end
          sort[numberVub] = -weight;
          continuous[numberVub++] = iCont;
        }
      }
    }
    if (type > 0) {
      // take so many
      CoinSort_2(sort, sort + numberVub, continuous);
      numberVub = std::min(numberVub, type);
    }
    delete[] sort;
  } else {
    for (iColumn = 0; iColumn < numberColumns; iColumn++)
      continuous[iColumn] = iColumn;
    numberVub = numberColumns;
  }
  bool feasible = tightenVubs(numberVub, continuous, useCutoff);
  delete[] continuous;

  return feasible;
}
// This version is just handed a list of variables
bool CbcModel::tightenVubs(int numberSolves, const int *which,
  double useCutoff)
{

  int numberColumns = solver_->getNumCols();

  int iColumn;

  OsiSolverInterface *solver = solver_;
  double saveCutoff = getCutoff();

  double *objective = new double[numberColumns];
  memcpy(objective, solver_->getObjCoefficients(),
    numberColumns * sizeof(double));
  double direction = solver_->getObjSenseInCbc();

  // add in objective if there is a cutoff
  if (useCutoff < 1.0e30) {
    // get new version of model
    solver = solver_->clone();
    CoinPackedVector newRow;
    for (iColumn = 0; iColumn < numberColumns; iColumn++) {
      solver->setObjCoeff(iColumn, 0.0); // zero out in new model
      if (objective[iColumn])
        newRow.insert(iColumn, direction * objective[iColumn]);
    }
    solver->addRow(newRow, -COIN_DBL_MAX, useCutoff);
    // signal no objective
    delete[] objective;
    objective = nullptr;
  }
  setCutoff(COIN_DBL_MAX);

  bool *vub = new bool[numberColumns];
  int iVub;

  // mark vub columns
  for (iColumn = 0; iColumn < numberColumns; iColumn++)
    vub[iColumn] = false;
  for (iVub = 0; iVub < numberSolves; iVub++)
    vub[which[iVub]] = true;
  OsiCuts cuts;
  // First tighten bounds anyway if CglProbing there
  CglProbing *generator = nullptr;
  int iGen;
  // reset probing info
  // if (probingInfo_)
  // probingInfo_->initializeFixing();
  for (iGen = 0; iGen < numberCutGenerators_; iGen++) {
    generator = dynamic_cast< CglProbing * >(generator_[iGen]->generator());
    if (generator)
      break;
  }
  int numberFixed = 0;
  int numberTightened = 0;
  int numberFixedByProbing = 0;
  int numberTightenedByProbing = 0;
  int printFrequency = (numberSolves + 19) / 20; // up to 20 messages
  int save[4] = { 0, 0, 0, 0 };
  if (generator) {
    // set to cheaper and then restore at end
    save[0] = generator->getMaxPass();
    save[1] = generator->getMaxProbe();
    save[2] = generator->getMaxLook();
    save[3] = generator->rowCuts();
    generator->setMaxPass(1);
    generator->setMaxProbe(10);
    generator->setMaxLook(50);
    generator->setRowCuts(0);

    // Probing - return tight column bounds
    CglTreeInfo info;
    generator->generateCutsAndModify(*solver, cuts, &info);
    const double *tightLower = generator->tightLower();
    const double *lower = solver->getColLower();
    const double *tightUpper = generator->tightUpper();
    const double *upper = solver->getColUpper();
    for (iColumn = 0; iColumn < numberColumns; iColumn++) {
      // Same "general-integer tightLower()/tightUpper() cascade" hazard as
      // CbcCutGenerator.cpp -- only trust these for binary columns, since
      // CglProbing's internal tighten() has been shown to sometimes push an
      // unsound bound onto general-integer variables (see the
      // skipGenIntColCuts fix in CglProbing.cpp, and the analogous fix in
      // CbcCutGenerator.cpp, both from the nu25-pr12 WRONG_OBJ
      // investigation).
      bool isBinaryVub = (upper[iColumn] - lower[iColumn] <= 1.0 + 1.0e-8) && lower[iColumn] >= -1.0e-8 && upper[iColumn] <= 1.0 + 1.0e-8;
      if (!isBinaryVub)
        continue;
      double newUpper = tightUpper[iColumn];
      double newLower = tightLower[iColumn];
      if (newUpper < upper[iColumn] - 1.0e-8 * (fabs(upper[iColumn]) + 1) || newLower > lower[iColumn] + 1.0e-8 * (fabs(lower[iColumn]) + 1)) {
        if (newUpper < newLower) {
          fprintf(stderr, "Problem is infeasible\n");
          return false;
        }
        if (newUpper == newLower) {
          numberFixed++;
          numberFixedByProbing++;
          solver->setColLower(iColumn, newLower);
          solver->setColUpper(iColumn, newUpper);
          COIN_DETAIL_PRINT(printf("Column %d, new bounds %g %g\n", iColumn,
            newLower, newUpper));
        } else if (vub[iColumn]) {
          numberTightened++;
          numberTightenedByProbing++;
          if (!solver->isInteger(iColumn)) {
            // relax
            newLower = std::max(lower[iColumn],
              newLower - 1.0e-5 * (fabs(lower[iColumn]) + 1));
            newUpper = std::min(upper[iColumn],
              newUpper + 1.0e-5 * (fabs(upper[iColumn]) + 1));
          }
          solver->setColLower(iColumn, newLower);
          solver->setColUpper(iColumn, newUpper);
        }
      }
    }
  }
  CoinWarmStart *ws = solver->getWarmStart();
  double *solution = new double[numberColumns];
  memcpy(solution, solver->getColSolution(), numberColumns * sizeof(double));
  for (iColumn = 0; iColumn < numberColumns; iColumn++)
    solver->setObjCoeff(iColumn, 0.0);
  // solver->messageHandler()->setLogLevel(2);
  for (iVub = 0; iVub < numberSolves; iVub++) {
    iColumn = which[iVub];
    int iTry;
    for (iTry = 0; iTry < 2; iTry++) {
      double saveUpper = solver->getColUpper()[iColumn];
      double saveLower = solver->getColLower()[iColumn];
      double value;
      if (iTry == 1) {
        // try all way up
        solver->setObjCoeff(iColumn, -1.0);
      } else {
        // try all way down
        solver->setObjCoeff(iColumn, 1.0);
      }
      solver->initialSolve();
      setPointers(continuousSolver_);
      value = solver->getColSolution()[iColumn];
      bool change = false;
      if (iTry == 1) {
        if (value < saveUpper - 1.0e-4) {
          if (solver->isInteger(iColumn)) {
            value = floor(value + 0.00001);
          } else {
            // relax a bit
            value = std::min(saveUpper, value + 1.0e-8 * (fabs(saveUpper) + 1));
          }
          if (value - saveLower < 1.0e-7)
            value = saveLower; // make sure exactly same
          solver->setColUpper(iColumn, value);
          saveUpper = value;
          change = true;
        }
      } else {
        if (value > saveLower + 1.0e-4) {
          if (solver->isInteger(iColumn)) {
            value = ceil(value - 0.00001);
          } else {
            // relax a bit
            value = std::max(saveLower, value - 1.0e-8 * (fabs(saveLower) + 1));
          }
          if (saveUpper - value < 1.0e-7)
            value = saveUpper; // make sure exactly same
          solver->setColLower(iColumn, value);
          saveLower = value;
          change = true;
        }
      }
      solver->setObjCoeff(iColumn, 0.0);
      if (change) {
        if (saveUpper == saveLower)
          numberFixed++;
        else
          numberTightened++;
        int saveFixed = numberFixed;

        int jColumn;
        if (generator) {
          // Probing - return tight column bounds
          cuts = OsiCuts();
          CglTreeInfo info;
          generator->generateCutsAndModify(*solver, cuts, &info);
          const double *tightLower = generator->tightLower();
          const double *lower = solver->getColLower();
          const double *tightUpper = generator->tightUpper();
          const double *upper = solver->getColUpper();
          for (jColumn = 0; jColumn < numberColumns; jColumn++) {
            // See the isBinaryVub comment earlier in this function -- same
            // hazard applies here.
            bool isBinaryVub2 = (upper[jColumn] - lower[jColumn] <= 1.0 + 1.0e-8) && lower[jColumn] >= -1.0e-8 && upper[jColumn] <= 1.0 + 1.0e-8;
            if (!isBinaryVub2)
              continue;
            double newUpper = tightUpper[jColumn];
            double newLower = tightLower[jColumn];
            if (newUpper < upper[jColumn] - 1.0e-8 * (fabs(upper[jColumn]) + 1) || newLower > lower[jColumn] + 1.0e-8 * (fabs(lower[jColumn]) + 1)) {
              if (newUpper < newLower) {
                fprintf(stderr, "Problem is infeasible\n");
                delete[] solution;
                return false;
              }
              if (newUpper == newLower) {
                numberFixed++;
                numberFixedByProbing++;
                solver->setColLower(jColumn, newLower);
                solver->setColUpper(jColumn, newUpper);
              } else if (vub[jColumn]) {
                numberTightened++;
                numberTightenedByProbing++;
                if (!solver->isInteger(jColumn)) {
                  // relax
                  newLower = std::max(lower[jColumn],
                    newLower - 1.0e-8 * (fabs(lower[jColumn]) + 1));
                  newUpper = std::min(upper[jColumn],
                    newUpper + 1.0e-8 * (fabs(upper[jColumn]) + 1));
                }
                solver->setColLower(jColumn, newLower);
                solver->setColUpper(jColumn, newUpper);
              }
            }
          }
        }
        if (numberFixed > saveFixed) {
          // original solution may not be feasible
          // go back to true costs to solve if exists
          if (objective) {
            for (jColumn = 0; jColumn < numberColumns; jColumn++)
              solver->setObjCoeff(jColumn, objective[jColumn]);
          }
          solver->setColSolution(solution);
          solver->setWarmStart(ws);
          solver->resolve();
          if (!solver->isProvenOptimal()) {
            fprintf(stderr, "Problem is infeasible\n");
            if (vub)
              delete[] vub;
            return false;
          }
          delete ws;
          ws = solver->getWarmStart();
          memcpy(solution, solver->getColSolution(),
            numberColumns * sizeof(double));
          for (jColumn = 0; jColumn < numberColumns; jColumn++)
            solver->setObjCoeff(jColumn, 0.0);
        }
      }
      solver->setColSolution(solution);
      solver->setWarmStart(ws);
    }
    if (iVub % printFrequency == 0)
      handler_->message(CBC_VUB_PASS, messages_)
        << iVub + 1 << numberFixed << numberTightened << CoinMessageEol;
  }
  handler_->message(CBC_VUB_END, messages_)
    << numberFixed << numberTightened << CoinMessageEol;
  delete ws;
  delete[] solution;
  // go back to true costs to solve if exists
  if (objective) {
    for (iColumn = 0; iColumn < numberColumns; iColumn++)
      solver_->setObjCoeff(iColumn, objective[iColumn]);
    delete[] objective;
  }
  delete[] vub;
  if (generator) {
    /*printf("Probing fixed %d and tightened %d\n",
           numberFixedByProbing,
           numberTightenedByProbing);*/
    if (generator_[iGen]->howOften() == -1 && (numberFixedByProbing + numberTightenedByProbing) * 5 > (numberFixed + numberTightened))
      generator_[iGen]->setHowOften(1000000 + 1);
    generator->setMaxPass(save[0]);
    generator->setMaxProbe(save[1]);
    generator->setMaxLook(save[2]);
    generator->setRowCuts(save[3]);
  }

  if (solver != solver_) {
    // move bounds across
    const double *lower = solver->getColLower();
    const double *upper = solver->getColUpper();
    const double *lowerOrig = solver_->getColLower();
    const double *upperOrig = solver_->getColUpper();
    for (iColumn = 0; iColumn < numberColumns; iColumn++) {
      solver_->setColLower(iColumn,
        std::max(lower[iColumn], lowerOrig[iColumn]));
      solver_->setColUpper(iColumn,
        std::min(upper[iColumn], upperOrig[iColumn]));
    }
    delete solver;
  }
  setCutoff(saveCutoff);
  return true;
}
// Pass in Message handler (not deleted at end)
void CbcModel::passInMessageHandler(CoinMessageHandler *handler)
{
  if (defaultHandler_) {
    delete handler_;
    handler_ = nullptr;
  }
  defaultHandler_ = false;
  handler_ = handler;
  if (solver_)
    solver_->passInMessageHandler(handler);
  if (continuousSolver_)
    continuousSolver_->passInMessageHandler(handler);
  if (referenceSolver_)
    referenceSolver_->passInMessageHandler(handler);
  if (atSolutionSolver_)
    atSolutionSolver_->passInMessageHandler(handler);
}
void CbcModel::passInTreeHandler(CbcTree &tree)
{
  delete tree_;
  tree_ = tree.clone();
}
// Make sure region there
void CbcModel::reserveCurrentSolution(const double *solution)
{
  int numberColumns = getNumCols();
  if (!currentSolution_)
    currentSolution_ = new double[numberColumns];
  testSolution_ = currentSolution_;
  if (solution)
    memcpy(currentSolution_, solution, numberColumns * sizeof(double));
}
/* For passing in an CbcModel to do a sub Tree (with derived tree handlers).
   Passed in model must exist for duration of branch and bound
*/
void CbcModel::passInSubTreeModel(CbcModel &model) { subTreeModel_ = &model; }
// For retrieving a copy of subtree model with given OsiSolver or NULL
CbcModel *CbcModel::subTreeModel(OsiSolverInterface *solver) const
{
  const CbcModel *subModel = subTreeModel_;
  if (!subModel)
    subModel = this;
  // Get new copy
  CbcModel *newModel = new CbcModel(*subModel);
  if (solver)
    newModel->assignSolver(solver);
  return newModel;
}
// #############################################################################
//  Set/Get Application Data
//  This is a pointer that the application can store into and retrieve
//  from the solverInterface.
//  This field is the application to optionally define and use.
// #############################################################################

void CbcModel::setApplicationData(void *appData) { appData_ = appData; }
//-----------------------------------------------------------------------------
void *CbcModel::getApplicationData() const { return appData_; }
// Set a pointer to a row cut which will be added instead of normal branching.
void CbcModel::setNextRowCut(const OsiRowCut &cut)
{
  nextRowCut_ = new OsiRowCut(cut);
  nextRowCut_->setEffectiveness(COIN_DBL_MAX); // mark so will always stay
}
// Just update objectiveValue
void CbcModel::setBestObjectiveValue(double objectiveValue)
{
  bestObjective_ = objectiveValue;
}
double CbcModel::getBestPossibleObjValue() const
{
  return std::min(bestPossibleObjective_, bestObjective_) * solver_->getObjSense();
}
// Make given rows (L or G) into global cuts and remove from lp
void CbcModel::makeGlobalCuts(int number, const int *which)
{
  const double *rowLower = solver_->getRowLower();
  const double *rowUpper = solver_->getRowUpper();

  int numberRows = solver_->getNumRows();

  // Row copy
  const double *elementByRow = solver_->getMatrixByRow()->getElements();
  const int *column = solver_->getMatrixByRow()->getIndices();
  const CoinBigIndex *rowStart = solver_->getMatrixByRow()->getVectorStarts();
  const int *rowLength = solver_->getMatrixByRow()->getVectorLengths();

  // Not all rows may be good so we need new array
  int *whichDelete = new int[numberRows];
  int nDelete = 0;
  for (int i = 0; i < number; i++) {
    int iRow = which[i];
    if (iRow >= 0 && iRow < numberRows) {
      if (rowLower[iRow] < -1.0e20 || rowUpper[iRow] > 1.0e20) {
        whichDelete[nDelete++] = iRow;
        OsiRowCut thisCut;
        thisCut.setLb(rowLower[iRow]);
        thisCut.setUb(rowUpper[iRow]);
        CoinBigIndex start = rowStart[iRow];
        thisCut.setRow(rowLength[iRow], column + start, elementByRow + start,
          false);
        thisCut.setGloballyValid(true);
        globalCuts_.addCutIfNotDuplicate(thisCut);
      }
    }
  }
  if (nDelete)
    solver_->deleteRows(nDelete, whichDelete);
  delete[] whichDelete;
}
// Make given cut into a global cut
int CbcModel::makeGlobalCut(const OsiRowCut *cut)
{
  if (cut->row().getNumElements() > 1 - 1) {
    OsiRowCut newCut(*cut);
    newCut.setGloballyValidAsInteger(2);
    newCut.mutableRow().setTestForDuplicateIndex(false);
    return globalCuts_.addCutIfNotDuplicate(newCut, 1);
  } else {
    assert(cut->row().getNumElements() == 1);
    int iColumn = cut->row().getIndices()[0];
    double value = cut->row().getElements()[0];
    double lb = cut->lb();
    double ub = cut->ub();
    if (value > 0) {
      if (lb > -COIN_DBL_MAX)
        lb /= value;
      if (ub < COIN_DBL_MAX)
        ub /= value;
    } else {
      double saveUb = ub;
      if (lb > -COIN_DBL_MAX)
        ub = lb / value;
      else
        ub = COIN_DBL_MAX;
      if (saveUb < COIN_DBL_MAX)
        lb = saveUb / value;
      else
        lb = -COIN_DBL_MAX;
    }
#if PRINT_CONFLICT == 0
    if (handler_->logLevel() > 1) {
#endif
      printf("Conflict cut at depth %d (%d elements)\n", currentDepth_,
        cut->row().getNumElements());
      cut->print();
#if PRINT_CONFLICT == 0
    }
#endif
    const double *lower;
    const double *upper;
    if (topOfTree_) {
      lower = topOfTree_->lower();
      upper = topOfTree_->upper();
      lb = std::max(lb, lower[iColumn]);
      topOfTree_->setColLower(iColumn, lb);
      ub = std::min(ub, upper[iColumn]);
      topOfTree_->setColUpper(iColumn, ub);
    } else {
      lower = solver_->getColLower();
      upper = solver_->getColUpper();
      lb = std::max(lb, lower[iColumn]);
      solver_->setColLower(iColumn, lb);
      ub = std::min(ub, upper[iColumn]);
      solver_->setColUpper(iColumn, ub);
    }
    return 1;
  }
}
// Make given cut into a global cut
int CbcModel::makeGlobalCut(const OsiRowCut &cut)
{
  OsiRowCut newCut(cut);
  newCut.setGloballyValid(true);
  newCut.mutableRow().setTestForDuplicateIndex(false);
  return globalCuts_.addCutIfNotDuplicate(newCut);
}
// Make given column cut into a global cut
void CbcModel::makeGlobalCut(const OsiColCut *cut)
{
  const double *lower;
  const double *upper;
  if (topOfTree_) {
    lower = topOfTree_->lower();
    upper = topOfTree_->upper();
  } else {
    lower = solver_->getColLower();
    upper = solver_->getColUpper();
  }
  int nLower = cut->lbs().getNumElements();
  const int *indexLower = cut->lbs().getIndices();
  const double *boundLower = cut->lbs().getElements();
  for (int i = 0; i < nLower; i++) {
    int iColumn = indexLower[i];
    double newValue = std::max(lower[iColumn], boundLower[iColumn]);
    if (topOfTree_)
      topOfTree_->setColLower(iColumn, newValue);
    else
      solver_->setColLower(iColumn, newValue);
  }
  int nUpper = cut->ubs().getNumElements();
  const int *indexUpper = cut->ubs().getIndices();
  const double *boundUpper = cut->ubs().getElements();
  for (int i = 0; i < nUpper; i++) {
    int iColumn = indexUpper[i];
    double newValue = std::min(upper[iColumn], boundUpper[iColumn]);
    if (topOfTree_)
      topOfTree_->setColUpper(iColumn, newValue);
    else
      solver_->setColUpper(iColumn, newValue);
  }
}
// Make given column cut into a global cut
void CbcModel::makeGlobalCut(const OsiColCut &cut)
{
  const double *lower;
  const double *upper;
  if (topOfTree_) {
    lower = topOfTree_->lower();
    upper = topOfTree_->upper();
  } else {
    lower = solver_->getColLower();
    upper = solver_->getColUpper();
  }
  int nLower = cut.lbs().getNumElements();
  const int *indexLower = cut.lbs().getIndices();
  const double *boundLower = cut.lbs().getElements();
  for (int i = 0; i < nLower; i++) {
    int iColumn = indexLower[i];
    double newValue = std::max(lower[iColumn], boundLower[iColumn]);
    if (topOfTree_)
      topOfTree_->setColLower(iColumn, newValue);
    else
      solver_->setColLower(iColumn, newValue);
  }
  int nUpper = cut.ubs().getNumElements();
  const int *indexUpper = cut.ubs().getIndices();
  const double *boundUpper = cut.ubs().getElements();
  for (int i = 0; i < nUpper; i++) {
    int iColumn = indexUpper[i];
    double newValue = std::min(upper[iColumn], boundUpper[iColumn]);
    if (topOfTree_)
      topOfTree_->setColUpper(iColumn, newValue);
    else
      solver_->setColUpper(iColumn, newValue);
  }
}
// Make partial cut into a global cut and save
void CbcModel::makePartialCut(const OsiRowCut *partialCut,
  const OsiSolverInterface *solver)
{
  // get greedy cut
  double bSum = partialCut->lb();
  assert(bSum < 0.0);
  if (!solver)
    solver = solver_;
  int nConflict = partialCut->row().getNumElements();
  const int *column = partialCut->row().getIndices();
  const double *element = partialCut->row().getElements();
  double *originalLower = topOfTree_->mutableLower();
  const double *columnLower = solver->getColLower();
  double *originalUpper = topOfTree_->mutableUpper();
  const double *columnUpper = solver->getColUpper();
  int nC = nConflict;
  while (nConflict) {
    int iColumn = column[nConflict - 1];
    double farkasValue = element[nConflict - 1];
    double change;
    if (farkasValue > 0.0) {
      change = farkasValue * (originalUpper[iColumn] - columnUpper[iColumn]);
    } else {
      change = farkasValue * (originalLower[iColumn] - columnLower[iColumn]);
    }
    if (bSum + change > -1.0e-4)
      break;
    nConflict--;
    bSum += change;
  }
  OsiRowCut newCut;
  newCut.setUb(COIN_DBL_MAX);
  double lo = 1.0;
  double *values = new double[nConflict];
  for (int i = 0; i < nConflict; i++) {
    int iColumn = column[i];
    if (originalLower[iColumn] == columnLower[iColumn]) {
      // must be at least one higher
      values[i] = 1.0;
      lo += originalLower[iColumn];
    } else {
      // must be at least one lower
      values[i] = -1.0;
      lo -= originalUpper[iColumn];
    }
  }
  newCut.setLb(lo);
  newCut.setRow(nConflict, column, values);
  printf("CUTa has %d (started at %d) - final bSum %g - depth %d\n", nConflict,
    nC, bSum, currentDepth_);
  if (nConflict > 1) {
#ifdef CHECK_KNOWN_SOLUTION
    if ((specialOptions_ & 1) != 0) {
      const OsiRowCutDebugger *debugger = continuousSolver_->getRowCutDebugger();
      if (debugger) {
        if (debugger->invalidCut(newCut)) {
          continuousSolver_->applyRowCuts(1, &newCut);
          continuousSolver_->writeMps("bad");
        }
        CoinAssert(!debugger->invalidCut(newCut));
      }
    }
#endif
    newCut.setGloballyValidAsInteger(2);
    newCut.mutableRow().setTestForDuplicateIndex(false);
    globalCuts_.addCutIfNotDuplicate(newCut);
  } else {
    // change bounds
    int iColumn = column[0];
    if (values[0] < 0.0) {
      // change upper bound
      double newUpper = -lo;
      assert(newUpper < originalUpper[iColumn]);
      printf("Changing upper bound on %d from %g to %g\n", iColumn,
        originalUpper[iColumn], newUpper);
      originalUpper[iColumn] = newUpper;
    } else {
      // change lower bound
      double newLower = lo;
      assert(newLower > originalLower[iColumn]);
      printf("Changing lower bound on %d from %g to %g\n", iColumn,
        originalLower[iColumn], newLower);
      originalLower[iColumn] = newLower;
    }
  }
  // add to partial cuts
  if (globalConflictCuts_) {
    globalConflictCuts_->addCutIfNotDuplicateWhenGreedy(*partialCut, 2);
  }
  delete[] values;
}
// Make partial cuts into global cuts
void CbcModel::makeGlobalCuts() {}
void CbcModel::setNodeComparison(CbcCompareBase *compare)
{
  delete nodeCompare_;
  nodeCompare_ = compare->clone();
}
void CbcModel::setNodeComparison(CbcCompareBase &compare)
{
  delete nodeCompare_;
  nodeCompare_ = compare.clone();
}
void CbcModel::setProblemFeasibility(CbcFeasibilityBase *feasibility)
{
  delete problemFeasibility_;
  problemFeasibility_ = feasibility->clone();
}
void CbcModel::setProblemFeasibility(CbcFeasibilityBase &feasibility)
{
  delete problemFeasibility_;
  problemFeasibility_ = feasibility.clone();
}
// Set the strategy. Clones
void CbcModel::setStrategy(CbcStrategy &strategy)
{
  delete strategy_;
  strategy_ = strategy.clone();
}
// Increases usedInSolution for nonzeros
void CbcModel::incrementUsed(const double *solution)
{
  if (usedInSolution_) {
    // might as well mark all including continuous
    int numberColumns = solver_->getNumCols();
    for (int i = 0; i < numberColumns; i++) {
      if (solution[i])
        usedInSolution_[i]++;
    }
  }
}
// Are there numerical difficulties (for initialSolve) ?
bool CbcModel::isInitialSolveAbandoned() const
{
  if (status_ != -1) {
    return false;
  } else {
    return solver_->isAbandoned();
  }
}
// Is optimality proven (for initialSolve) ?
bool CbcModel::isInitialSolveProvenOptimal() const
{
  if (status_ != -1) {
    return fabs(originalContinuousObjective_) < 1.0e50;
  } else {
    return solver_->isProvenOptimal();
  }
}
// Is primal infeasiblity proven (for initialSolve) ?
bool CbcModel::isInitialSolveProvenPrimalInfeasible() const
{
  if (status_ != -1) {
    if (status_ == 0 && secondaryStatus_ == 7)
      return false;
    else
      return originalContinuousObjective_ >= 1.0e50;
  } else {
    return solver_->isProvenPrimalInfeasible();
  }
}
// Is dual infeasiblity proven (for initialSolve) ?
bool CbcModel::isInitialSolveProvenDualInfeasible() const
{
  if (status_ != -1) {
    if (status_ == 0 && secondaryStatus_ == 7)
      return true;
    else
      return false;
  } else {
    return solver_->isProvenDualInfeasible();
  }
}
// Set pointers for speed
void CbcModel::setPointers(const OsiSolverInterface *solver)
{
  /// Pointer to array[getNumCols()] (for speed) of column lower bounds
  cbcColLower_ = solver_->getColLower();
  /// Pointer to array[getNumCols()] (for speed) of column upper bounds
  cbcColUpper_ = solver_->getColUpper();
  /// Pointer to array[getNumRows()] (for speed) of row lower bounds
  cbcRowLower_ = solver_->getRowLower();
  /// Pointer to array[getNumRows()] (for speed) of row upper bounds
  cbcRowUpper_ = solver_->getRowUpper();
  /// Pointer to array[getNumCols()] (for speed) of primal solution vector
  cbcColSolution_ = solver_->getColSolution();
  /// Pointer to array[getNumRows()] (for speed) of dual prices
  cbcRowPrice_ = solver_->getRowPrice();
  /// Get a pointer to array[getNumCols()] (for speed) of reduced costs
  if (solverCharacteristics_ && solverCharacteristics_->reducedCostsAccurate())
    cbcReducedCost_ = solver_->getReducedCost();
  else
    cbcReducedCost_ = nullptr;
  /// Pointer to array[getNumRows()] (for speed) of row activity levels.
  cbcRowActivity_ = solver_->getRowActivity();
  dblParam_[CbcCurrentObjectiveValue] = solver->getObjValue();
  dblParam_[CbcCurrentMinimizationObjectiveValue] = dblParam_[CbcCurrentObjectiveValue] * dblParam_[CbcOptimizationDirection];
}

/*
  Delete any existing handler and create a clone of the one supplied.
*/
void CbcModel::passInEventHandler(const CbcEventHandler *eventHandler)
{
  delete eventHandler_;
  eventHandler_ = nullptr;
  if (eventHandler) {
    eventHandler_ = eventHandler->clone();
    eventHandler_->setModel(this);
  }
}

/*
  CbcEventHandler* CbcModel::eventHandler is inlined in CbcModel.hpp.
*/

// Encapsulates solver resolve
int CbcModel::resolve(OsiSolverInterface *solver)
{
  numberSolves_++;
  OsiClpSolverInterface *clpSolver = dynamic_cast< OsiClpSolverInterface * >(solver);
#ifdef CLIQUE_ANALYSIS
  if (probingInfo_ && currentDepth_ > 0) {
    int nFix = probingInfo_->fixColumns(*solver);
#ifdef SWITCH_VARIABLES
    if (nFix > 0)
      fixAssociated(solver_, 0);
#endif
    if (nFix < 0) {
      if (clpSolver)
        clpSolver->getModelPtr()->setProblemStatus(1);
      return -1;
    }
  }
#endif
  if (clpSolver) {
    /*bool takeHint;
        OsiHintStrength strength;
        bool gotHint =
       (clpSolver->getHintParam(OsiDoDualInResolve,takeHint,strength)); assert
       (gotHint); int algorithm=-1; if (strength!=OsiHintIgnore) algorithm =
       takeHint ? -1 : 1; assert (algorithm==-1);*/
    // clpSolver->setHintParam(OsiDoDualInResolve,true,OsiHintTry);
    ClpSimplex *clpSimplex = clpSolver->getModelPtr();
    int save = clpSimplex->specialOptions();
    if ((moreSpecialOptions_ & 8388608) == 0)
      clpSimplex->setSpecialOptions(
        save | 0x11000000); // say is Cbc (and in branch and bound)
    else
      clpSimplex->setSpecialOptions(
        save | 0x11200000); // say is Cbc (and in branch and bound - but save ray)
    int save2 = clpSolver->specialOptions();
    if (false && (save2 & 2048) == 0) {
      // see if worthwhile crunching
      int nFixed = 0;
      const double *columnLower = clpSimplex->columnLower();
      const double *columnUpper = clpSimplex->columnUpper();
      for (int i = 0; i < numberIntegers_; i++) {
        int iColumn = integerVariable_[i];
        if (columnLower[iColumn] == columnUpper[iColumn])
          nFixed++;
      }
      if (nFixed * 20 < clpSimplex->numberColumns()) {
        double d = nFixed;
        printf("%d fixed out of %d - ratio %g\n", nFixed,
          clpSimplex->numberColumns(), d / clpSimplex->numberColumns());
        clpSolver->setSpecialOptions(save2 | 2048);
      }
    }
#ifdef CHECK_KNOWN_SOLUTION
    bool onOptimalPath = false;
    if ((specialOptions_ & 1) != 0) {
      const OsiRowCutDebugger *debugger = solver_->getRowCutDebugger();
      if (debugger) {
        onOptimalPath = true;
        printf("On optimal path before resolve\n");
      }
    }
#endif
    // Propagate remaining global time limit to CLP so that long LP solves
    // (both cut-generation re-solves and B&B node solves) cannot outlast the
    // budget.  All node-level LP calls funnel through this function.
    if (dblParam_[CbcMaximumSeconds] < 1.0e8) {
      double remaining = std::max(dblParam_[CbcMaximumSeconds] - getCurrentSeconds(), 0.0);
      if (useElapsedTime())
        clpSimplex->setMaximumWallSeconds(remaining);
      else
        clpSimplex->setMaximumSeconds(remaining);
    }
    clpSolver->resolve();
    clpSimplex->setMaximumSeconds(-1.0);
    clpSimplex->setMaximumWallSeconds(-1.0);
#ifdef CHECK_RAY
    static int nSolves = 0;
    static int nInfSolves = 0;
    static int nRays = 0;
    nSolves++;
    if (!parentModel_ && clpSolver->getModelPtr()->problemStatus() == 1 && (clpSolver->getModelPtr()->specialOptions() & 32) != 0) {
      nInfSolves++;
      if (clpSolver->getModelPtr()->infeasibilityRay())
        nRays++;
    }
    if ((nSolves % 1000) == 0)
      printf("ZZ %d solves, %d infeasible %d rays\n", nSolves, nInfSolves,
        nRays);
#endif
#ifdef CHECK_KNOWN_SOLUTION
    if ((specialOptions_ & 1) != 0 && onOptimalPath) {
      const OsiRowCutDebugger *debugger = solver_->getRowCutDebugger();
      if (debugger && solver_->isProvenOptimal()) {
        printf("On optimal path after resolve\n");//solver_->writeMpsNative("/tmp/ok.mps",NULL,NULL); 
      } else {
        solver_->writeMpsNative("badSolve.mps", nullptr, nullptr, 2);
        printf("NOT on optimal path after resolve\n");
      }
    }
#endif
    if (!numberNodes_) {
      double error = std::max(clpSimplex->largestDualError(),
        clpSimplex->largestPrimalError());
      if (error > 1.0e-2 || !clpSolver->isProvenOptimal()) {
        // NOTE: even when Clp *reports* isProvenOptimal() == true, a large
        // largestDualError()/largestPrimalError() means that "optimal"
        // claim cannot be trusted -- on severely ill-conditioned LPs (e.g.
        // after many passes of cut generation widen the coefficient/RHS
        // range further) Clp can converge to a numerically garbage solution
        // (wildly wrong objective, sometimes many orders of magnitude off)
        // while still declaring victory. Previously this branch only ran
        // when Clp openly admitted failure (!isProvenOptimal()), so a
        // "confidently wrong" solve was accepted as-is: CBC would treat the
        // garbage objective as a valid new dual bound, eventually pruning
        // away the true optimum and reporting the problem as infeasible.
        // Trigger the same all-slack-basis / dual-off recovery whenever the
        // error is large, regardless of what Clp claims about optimality.
        if (!clpSolver->isProvenOptimal() || error > 1.0e-2) {
          // check if proven infeasible i.e. bad bounds
          int numberColumns = clpSolver->getNumCols();
          const double *columnLower = clpSolver->getColLower();
          const double *columnUpper = clpSolver->getColUpper();
          bool provenInfeasible = false;
          for (int i = 0; i < numberColumns; i++) {
            if (columnLower[i] > columnUpper[i]) {
              provenInfeasible = true;
            }
          }
          if (!provenInfeasible) {
            clpSolver->setSpecialOptions(save2 | 2048);
            clpSimplex->allSlackBasis(true);
            if (dblParam_[CbcMaximumSeconds] < 1.0e8) {
              double remaining = std::max(dblParam_[CbcMaximumSeconds] - getCurrentSeconds(), 0.0);
              if (useElapsedTime())
                clpSimplex->setMaximumWallSeconds(remaining);
              else
                clpSimplex->setMaximumSeconds(remaining);
            }
            clpSolver->resolve();
            clpSimplex->setMaximumSeconds(-1.0);
            clpSimplex->setMaximumWallSeconds(-1.0);
            double errorAfterSlackRestart = std::max(clpSimplex->largestDualError(),
              clpSimplex->largestPrimalError());
            if (!clpSolver->isProvenOptimal() || errorAfterSlackRestart > 1.0e-2) {
              bool takeHint;
              OsiHintStrength strength;
              clpSolver->getHintParam(OsiDoDualInResolve, takeHint, strength);
              clpSolver->setHintParam(OsiDoDualInResolve, false, OsiHintDo);
              if (dblParam_[CbcMaximumSeconds] < 1.0e8) {
                double remaining = std::max(dblParam_[CbcMaximumSeconds] - getCurrentSeconds(), 0.0);
                if (useElapsedTime())
                  clpSimplex->setMaximumWallSeconds(remaining);
                else
                  clpSimplex->setMaximumSeconds(remaining);
              }
              clpSolver->resolve();
              clpSimplex->setMaximumSeconds(-1.0);
              clpSimplex->setMaximumWallSeconds(-1.0);
              clpSolver->setHintParam(OsiDoDualInResolve, takeHint, strength);
            }
          }
        }
        // make cuts safer
        for (int iCutGenerator = 0; iCutGenerator < numberCutGenerators_;
          iCutGenerator++) {
          CglCutGenerator *generator = generator_[iCutGenerator]->generator();
          CglGomory *cgl1 = dynamic_cast< CglGomory * >(generator);
          if (cgl1) {
            cgl1->setLimitAtRoot(cgl1->getLimit());
          }
          CglTwomir *cgl2 = dynamic_cast< CglTwomir * >(generator);
          if (cgl2) {
            generator_[iCutGenerator]->setHowOften(-100);
          }
        }
      }
    }
    clpSolver->setSpecialOptions(save2);
#if CBC_USEFUL_PRINTING > 1
    if (clpSimplex->numberIterations() > 1000)
      printf("node %d took %d iterations\n", numberNodes_,
        clpSimplex->numberIterations());
#endif
    clpSimplex->setSpecialOptions(save);
    // NOTE: this used to unconditionally rewrite a Clp status==4 ("stopped
    // due to errors" / numerically abandoned, see ClpModel::isAbandoned())
    // into problemStatus==1 (proven primal infeasible). That silently
    // destroyed the only signal (isAbandoned()) that callers further up the
    // call chain (resolve(CbcNodeInfo*,...), serialCuts(), the root
    // feasibility check in branchAndBound()) rely on to tell "this LP resolve
    // never actually finished" apart from "this LP is genuinely infeasible".
    // On a severely ill-conditioned root LP (huge coefficient/RHS/bound
    // ranges), Clp can abandon a resolve for numerical reasons with plenty of
    // wall-clock budget still remaining; forcing that into "infeasible" here
    // caused the whole model to be wrongly reported as proven infeasible
    // after cut generation, even though the LP was never actually solved to
    // a conclusive status. Leave the real status (4) in place so it can
    // propagate honestly; see resolveHitTimeLimit() and the isAbandoned()
    // checks in resolve(CbcNodeInfo*,...) and branchAndBound().
  } else {
    solver->resolve();
  }
#ifdef SWITCH_VARIABLES
  if (solver_->isProvenOptimal()) {
    int nBad = checkAssociated(solver_, solver_->getColSolution(), 0);
    if (nBad)
      checkAssociated(solver_, solver_->getColSolution(), 1);
  }
#endif
  return solver->isProvenOptimal() ? 1 : 0;
}
#ifdef CLP_RESOLVE
// Special purpose resolve
int CbcModel::resolveClp(OsiClpSolverInterface *clpSolver, int type)
{
  numberSolves_++;
  ClpSimplex *clpSimplex = clpSolver->getModelPtr();
  int save = clpSimplex->specialOptions();
  clpSimplex->setSpecialOptions(
    save | 0x11000000); // say is Cbc (and in branch and bound)
  int save2 = clpSolver->specialOptions();
  clpSolver->resolve();
  if (!numberNodes_) {
    double error = std::max(clpSimplex->largestDualError(),
      clpSimplex->largestPrimalError());
    if (error > 1.0e-2 || !clpSolver->isProvenOptimal()) {
#if CBC_USEFUL_PRINTING > 1
      printf("Problem was %s largest dual error %g largest primal %g - safer "
             "cuts\n",
        clpSolver->isProvenOptimal() ? "optimal" : "!infeasible",
        clpSimplex->largestDualError(), clpSimplex->largestPrimalError());
#endif
      if (!clpSolver->isProvenOptimal()) {
        clpSolver->setSpecialOptions(save2 | 2048);
        clpSimplex->allSlackBasis(true);
        clpSolver->resolve();
        if (!clpSolver->isProvenOptimal()) {
          bool takeHint;
          OsiHintStrength strength;
          clpSolver->getHintParam(OsiDoDualInResolve, takeHint, strength);
          clpSolver->setHintParam(OsiDoDualInResolve, false, OsiHintDo);
          clpSolver->resolve();
          clpSolver->setHintParam(OsiDoDualInResolve, takeHint, strength);
        }
      }
      // make cuts safer
      for (int iCutGenerator = 0; iCutGenerator < numberCutGenerators_;
        iCutGenerator++) {
        CglCutGenerator *generator = generator_[iCutGenerator]->generator();
        CglGomory *cgl1 = dynamic_cast< CglGomory * >(generator);
        if (cgl1) {
          cgl1->setLimitAtRoot(cgl1->getLimit());
        }
        CglTwomir *cgl2 = dynamic_cast< CglTwomir * >(generator);
        if (cgl2) {
          generator_[iCutGenerator]->setHowOften(-100);
        }
      }
    }
  }
  clpSolver->setSpecialOptions(save2);
#if CBC_USEFUL_PRINTING > 1
  if (clpSimplex->numberIterations() > 1000)
    printf("node %d took %d iterations\n", numberNodes_,
      clpSimplex->numberIterations());
#endif
  if (type == 0 && clpSolver->isProvenOptimal()) {
    ClpSimplex newModel(*clpSimplex);
    newModel.primal();
    int numberColumns = newModel.numberColumns();
    int numberRows = newModel.numberRows();
    double *obj = new double[numberColumns];
    int *which = new int[numberColumns];
    const double *solution = clpSimplex->primalColumnSolution();
    double rhs = 1.0e-8;
    int numberObj = 0;
    double integerTolerance = getDblParam(CbcIntegerTolerance);
    double *objective = newModel.objective();
    for (int i = 0; i < numberColumns; i++) {
      if (objective[i]) {
        rhs += objective[i] * solution[i];
        obj[numberObj] = objective[i];
        which[numberObj++] = i;
        objective[i] = 0.0;
      }
    }
    if (numberObj) {
      newModel.addRow(numberObj, which, obj, -COIN_DBL_MAX, rhs);
    }
    delete[] obj;
    delete[] which;
    double *lower = newModel.columnLower();
    double *upper = newModel.columnUpper();
    int numberInf = 0;
    int numberLb = 0;
    int numberUb = 0;
    int numberInt = 0;
    double sumInf = 0.0;
    for (int i = 0; i < numberIntegers_; i++) {
      int iSequence = integerVariable_[i];
      double value = solution[iSequence];
      value = std::max(value, lower[iSequence]);
      value = std::min(value, upper[iSequence]);
      double nearest = floor(value + 0.5);
      if (value < lower[iSequence] + integerTolerance) {
        objective[iSequence] = 1.0;
        numberLb++;
      } else if (value > upper[iSequence] - integerTolerance) {
        objective[iSequence] = -1.0;
        numberUb++;
      } else if (fabs(value - nearest) <= integerTolerance) {
        // fix??
        lower[iSequence] = nearest;
        upper[iSequence] = nearest;
        numberInt++;
      } else {
        lower[iSequence] = floor(value);
        upper[iSequence] = ceil(value);
        if (value > nearest) {
          objective[iSequence] = 1.0;
          sumInf += value - nearest;
        } else {
          objective[iSequence] = -1.0;
          sumInf -= value - nearest;
        }
        numberInf++;
      }
    }
    printf("XX %d inf (sum %g), %d at lb %d at ub %d other integer\n",
      numberInf, sumInf, numberLb, numberUb, numberInt);
    if (numberInf) {
      newModel.primal(1);
      if (!newModel.isProvenOptimal()) {
        printf("not optimal - scaling issue - switch off\n");
        clpSimplex->setSpecialOptions(save);
        if (clpSimplex->status() == 4)
          clpSimplex->setProblemStatus(1);
        return clpSolver->isProvenOptimal() ? 1 : 0;
      }
      // newModel.writeMps("bad.mps");
      // assert (newModel.isProvenOptimal());
      printf("%d iterations\n", newModel.numberIterations());
      int numberInf2 = 0;
      int numberLb2 = 0;
      int numberUb2 = 0;
      int numberInt2 = 0;
      double sumInf2 = 0.0;
      const double *solution = newModel.primalColumnSolution();
      const double *lower = clpSimplex->columnLower();
      const double *upper = clpSimplex->columnUpper();
      for (int i = 0; i < numberIntegers_; i++) {
        int iSequence = integerVariable_[i];
        double value = solution[iSequence];
        value = std::max(value, lower[iSequence]);
        value = std::min(value, upper[iSequence]);
        double nearest = floor(value + 0.5);
        if (value < lower[iSequence] + integerTolerance) {
          numberLb2++;
        } else if (value > upper[iSequence] - integerTolerance) {
          numberUb2++;
        } else if (fabs(value - nearest) <= integerTolerance) {
          numberInt2++;
        } else {
          if (value > nearest) {
            sumInf2 += value - nearest;
          } else {
            sumInf2 -= value - nearest;
          }
          numberInf2++;
        }
      }
      printf("XXX %d inf (sum %g), %d at lb %d at ub %d other integer\n",
        numberInf2, sumInf2, numberLb2, numberUb2, numberInt2);
      if (sumInf2 < sumInf * 0.95) {
        printf("XXXX suminf reduced from %g (%d) to %g (%d)\n", sumInf,
          numberInf, sumInf2, numberInf2);
        if (numberObj) {
          newModel.deleteRows(1, &numberRows);
        }
        memcpy(newModel.objective(), clpSimplex->objective(),
          numberColumns * sizeof(double));
        memcpy(newModel.columnLower(), clpSimplex->columnLower(),
          numberColumns * sizeof(double));
        memcpy(newModel.columnUpper(), clpSimplex->columnUpper(),
          numberColumns * sizeof(double));
        newModel.setClpScaledMatrix(nullptr);
        newModel.primal(1);
        printf("%d iterations\n", newModel.numberIterations());
        int numberInf3 = 0;
        int numberLb3 = 0;
        int numberUb3 = 0;
        int numberInt3 = 0;
        double sumInf3 = 0.0;
        const double *solution = newModel.primalColumnSolution();
        const double *lower = clpSimplex->columnLower();
        const double *upper = clpSimplex->columnUpper();
        for (int i = 0; i < numberIntegers_; i++) {
          int iSequence = integerVariable_[i];
          double value = solution[iSequence];
          value = std::max(value, lower[iSequence]);
          value = std::min(value, upper[iSequence]);
          double nearest = floor(value + 0.5);
          if (value < lower[iSequence] + integerTolerance) {
            numberLb3++;
          } else if (value > upper[iSequence] - integerTolerance) {
            numberUb3++;
          } else if (fabs(value - nearest) <= integerTolerance) {
            numberInt3++;
          } else {
            if (value > nearest) {
              sumInf3 += value - nearest;
            } else {
              sumInf3 -= value - nearest;
            }
            numberInf3++;
          }
        }
        printf("XXXXX %d inf (sum %g), %d at lb %d at ub %d other integer\n",
          numberInf3, sumInf3, numberLb3, numberUb3, numberInt3);
        if (sumInf3 < sumInf * 0.95) {
          memcpy(clpSimplex->primalColumnSolution(),
            newModel.primalColumnSolution(),
            numberColumns * sizeof(double));
          memcpy(clpSimplex->dualColumnSolution(),
            newModel.dualColumnSolution(), numberColumns * sizeof(double));
          memcpy(clpSimplex->primalRowSolution(), newModel.primalRowSolution(),
            numberRows * sizeof(double));
          memcpy(clpSimplex->dualRowSolution(), newModel.dualRowSolution(),
            numberRows * sizeof(double));
          memcpy(clpSimplex->statusArray(), newModel.statusArray(),
            (numberColumns + numberRows) * sizeof(unsigned char));
          clpSolver->setWarmStart(nullptr);
        }
      }
    }
  }
  clpSimplex->setSpecialOptions(save);
  if (clpSimplex->status() == 4)
    clpSimplex->setProblemStatus(1);
  return clpSolver->isProvenOptimal() ? 1 : 0;
}
#endif
/*!
    \todo It'd be really nice if there were an overload for this method that
          allowed a separate value for the underlying solver's log level. The
          overload could be coded to allow an increase in the log level of the
          underlying solver.

          It's worth contemplating whether OSI should have a setLogLevel method
          that's more specific than the hint mechanism.
*/

// Set log level
void CbcModel::setLogLevel(int value)
{
  handler_->setLogLevel(value);
  // Reduce print out in Osi
  if (solver_) {
    int oldLevel = solver_->messageHandler()->logLevel();
    if (value < oldLevel)
      solver_->messageHandler()->setLogLevel(value);
    OsiClpSolverInterface *clpSolver = dynamic_cast< OsiClpSolverInterface * >(solver_);
    if (clpSolver) {
      ClpSimplex *clpSimplex = clpSolver->getModelPtr();
      oldLevel = clpSimplex->logLevel();
      if (value < oldLevel)
        clpSimplex->setLogLevel(value);
    }
  }
}

/* Pass in target solution and optional priorities.
   If priorities then >0 means only branch if incorrect
   while <0 means branch even if correct. +1 or -1 are
   highest priority */
void CbcModel::setHotstartSolution(const double *solution,
  const int *priorities)
{
  if (solution == nullptr) {
    delete[] hotstartSolution_;
    hotstartSolution_ = nullptr;
    delete[] hotstartPriorities_;
    hotstartPriorities_ = nullptr;
  } else {
    int numberColumns = solver_->getNumCols();
    hotstartSolution_ = CoinCopyOfArray(solution, numberColumns);
    hotstartPriorities_ = CoinCopyOfArray(priorities, numberColumns);
    for (int i = 0; i < numberColumns; i++) {
      if (hotstartSolution_[i] == -COIN_DBL_MAX) {
        hotstartSolution_[i] = 0.0;
        hotstartPriorities_[i] += 10000;
      }
      if (solver_->isInteger(i))
        hotstartSolution_[i] = floor(hotstartSolution_[i] + 0.5);
    }
  }
}
// Increment strong info
void CbcModel::incrementStrongInfo(int numberTimes, int numberIterations,
  int numberFixed, bool ifInfeasible)
{
  strongInfo_[0] += numberTimes;
  numberStrongIterations_ += numberIterations;
  strongInfo_[1] += numberFixed;
  if (ifInfeasible)
    strongInfo_[2]++;
}
/* Set objective value in a node.  This is separated out so that
   odd solvers can use.  It may look at extra information in
   solverCharacteriscs_ and will also use bound from parent node
*/
void CbcModel::setObjectiveValue(CbcNode *thisNode,
  const CbcNode *parentNode) const
{
  double newObjValue = solver_->getObjSenseInCbc() * solver_->getObjValue();
  // If odd solver take its bound
  if (solverCharacteristics_) {
    newObjValue = std::max(newObjValue, solverCharacteristics_->mipBound());
    // Reset bound anyway (no harm if not odd)
    solverCharacteristics_->setMipBound(-COIN_DBL_MAX);
  }
  // If not root then use max of this and parent
  if (parentNode)
    newObjValue = std::max(newObjValue, parentNode->objectiveValue());
  thisNode->setObjectiveValue(newObjValue);
}
// Current time since start of branchAndbound
double CbcModel::getCurrentSeconds() const
{
  if (!useElapsedTime())
    return CoinCpuTime() - getDblParam(CbcStartSeconds);
  else
    return CoinGetTimeOfDay() - getDblParam(CbcStartSeconds);
}

void CbcModel::startProgressClock()
{
  progressClockOrigin_ = useElapsedTime() ? CoinGetTimeOfDay() : CoinCpuTime();
  progressClockOriginSet_ = true;
}

double CbcModel::getProgressElapsedSeconds() const
{
  if (!progressClockOriginSet_)
    return getCurrentSeconds();
  const double now = useElapsedTime() ? CoinGetTimeOfDay() : CoinCpuTime();
  return std::max(0.0, now - progressClockOrigin_);
}

bool CbcModel::notifyStandaloneProgress(const CbcProgressInfo &info)
{
  progressInfo_ = info;
  return eventHandler_ && eventHandler_->event(CbcEventHandler::progress) == CbcEventHandler::stop;
}

void CbcModel::prepareStandaloneProgress()
{
  if (!standalonePreparation_ || standaloneProgressElapsed_ != useElapsedTime()) {
    startProgressClock();
    standaloneProgressElapsed_ = useElapsedTime();
  }
  standaloneProgress_ = true;
  standalonePreparation_ = true;
  standaloneProgressConsumed_ = false;
  progressLastPrimal_ = COIN_DBL_MAX;
  preSearchProgress_.clear();
  standaloneProgressModel_.reset();
}

void CbcModel::finishStandalonePreparation()
{
  if (standalonePreparation_)
    standaloneProgressModel_.reset(solver_->clone());
}

void CbcModel::beginStandaloneProgress()
{
  const bool keepClock = standalonePreparation_ && continueStandaloneProgress();
  progressCsv_.reset();
  preSearchProgress_.clear();
  progressLastPrimal_ = COIN_DBL_MAX;
  progressDualSeen_ = -COIN_DBL_MAX;
  progressInfo_ = CbcProgressInfo();
  if (!keepClock)
    startProgressClock();
  standaloneProgress_ = true;
  standalonePreparation_ = false;
  standaloneProgressConsumed_ = false;
  standaloneProgressElapsed_ = useElapsedTime();
  standaloneProgressModel_.reset(solver_->clone());
}

bool CbcModel::continueStandaloneProgress()
{
  if (!standaloneProgress_)
    return false;
  const OsiSolverInterface *old = standaloneProgressModel_.get();
  bool same = old && standaloneProgressElapsed_ == useElapsedTime()
    && old->getNumCols() == solver_->getNumCols()
    && old->getNumRows() == solver_->getNumRows()
    && old->getObjSense() == solver_->getObjSense();
  const OsiClpSolverInterface *clp = dynamic_cast< const OsiClpSolverInterface * >(solver_);
  if (clp && clp->numberSOS())
    same = false;
  for (int i = 0; same && i < numberObjects_; ++i)
    if (!dynamic_cast< const CbcSimpleInteger * >(object_[i]))
      same = false;
  for (int i = 0; same && i < numberCutGenerators_; ++i)
    if (generator_[i]->atSolution())
      same = false;
  double oldOffset = 0.0, newOffset = 0.0;
  if (same) {
    old->getDblParam(OsiObjOffset, oldOffset);
    solver_->getDblParam(OsiObjOffset, newOffset);
    same = oldOffset == newOffset;
  }
  for (int j = 0; same && j < solver_->getNumCols(); ++j)
    same = old->isInteger(j) == solver_->isInteger(j)
      && old->getColLower()[j] == solver_->getColLower()[j]
      && old->getColUpper()[j] == solver_->getColUpper()[j]
      && old->getObjCoefficients()[j] == solver_->getObjCoefficients()[j];
  for (int i = 0; same && i < solver_->getNumRows(); ++i)
    same = old->getRowLower()[i] == solver_->getRowLower()[i]
      && old->getRowUpper()[i] == solver_->getRowUpper()[i];
  if (same) {
    const CoinPackedMatrix *a = old->getMatrixByCol(), *b = solver_->getMatrixByCol();
    for (int j = 0; same && j < solver_->getNumCols(); ++j) {
      CoinShallowPackedVector av = a->getVector(j), bv = b->getVector(j);
      same = av.getNumElements() == bv.getNumElements();
      for (int k = 0; same && k < av.getNumElements(); ++k)
        same = av.getIndices()[k] == bv.getIndices()[k]
          && av.getElements()[k] == bv.getElements()[k];
    }
  }
  if (!same) {
    messageHandler()->message(CBC_GENERAL, messages())
      << "Standalone progress history discarded: model or clock changed" << CoinMessageEol;
    preSearchProgress_.clear();
    progressLastPrimal_ = COIN_DBL_MAX;
    progressDualSeen_ = -COIN_DBL_MAX;
    progressInfo_ = CbcProgressInfo();
    standaloneProgress_ = false;
    standalonePreparation_ = false;
    standaloneProgressModel_.reset();
  }
  return same;
}

bool CbcModel::takeStandaloneProgress()
{
  if (standaloneProgressConsumed_) {
    standaloneProgress_ = false;
    standalonePreparation_ = false;
    standaloneProgressModel_.reset();
    preSearchProgress_.clear();
    progressLastPrimal_ = COIN_DBL_MAX;
    return false;
  }
  const bool hadStandalone = standaloneProgress_ && !standalonePreparation_;
  if (!continueStandaloneProgress()) {
    if (hadStandalone) {
      standaloneProgress_ = true;
      standaloneProgressConsumed_ = true;
    }
    return false;
  }
  standaloneProgressConsumed_ = true;
  progressInfo_ = CbcProgressInfo();
  progressDualSeen_ = -COIN_DBL_MAX;
  return true;
}

CbcStandaloneProgressHistory CbcModel::standaloneProgressHistory() const
{
  CbcStandaloneProgressHistory result;
  result.clockOrigin = progressClockOrigin_;
  result.useElapsed = useElapsedTime();
  result.preparation = standalonePreparation_;
  result.model = standaloneProgressModel_;
  for (const PendingProgressIncumbent &event : preSearchProgress_)
    result.incumbents.push_back(std::make_pair(event.seconds, event.objective));
  return result;
}

void CbcModel::restoreStandaloneProgress(const CbcStandaloneProgressHistory &history)
{
  preSearchProgress_.clear();
  progressLastPrimal_ = COIN_DBL_MAX;
  for (const auto &event : history.incumbents) {
    preSearchProgress_.push_back({ event.first, event.second, "SppGrasp" });
    progressLastPrimal_ = std::min(progressLastPrimal_, event.second);
  }
  progressClockOrigin_ = history.clockOrigin;
  progressClockOriginSet_ = true;
  standaloneProgress_ = true;
  standalonePreparation_ = history.preparation;
  standaloneProgressConsumed_ = false;
  standaloneProgressElapsed_ = history.useElapsed;
  standaloneProgressModel_ = history.model;
}

void CbcModel::recordPreSearchIncumbent(double objective, const char *source)
{
  recordPreSearchIncumbent(objective, source, false);
}

void CbcModel::recordPreSearchIncumbent(double objective, const char *source,
  bool originalSense)
{
  if (originalSense && standaloneProgress_ && !modelFlipped() && solver_->getObjSense() < 0.0)
    objective = -objective;
  if (!std::isfinite(objective) || fabs(objective) >= 1.0e30 || !source)
    return;
  if (!progressClockOriginSet_)
    startProgressClock();
  if (objective >= progressLastPrimal_)
    return;
  const double seconds = getProgressElapsedSeconds();
  progressLastPrimal_ = objective;
  if (progressCsv_) {
    // The CSV may already be open when an early heuristic accepts a solution.
    // Record it without invoking progress callbacks before branchAndBound.
    fprintf(progressCsv_.get(), "%.9f,%.10g,-1e+50,%s,0\n", seconds,
      progressTrueObjValue(objective), source);
    fflush(progressCsv_.get());
    progressLastNotify_ = seconds;
  } else {
    preSearchProgress_.push_back({ seconds, objective, source });
  }
}

namespace {
// The integer column farthest from an integer value at the solver's current
// solution, or -1 if every integer column is exactly integral; away is its
// distance. Used by chooseBranch() for #543.
int largestIntegerAway(const CbcModel *model, double &away)
{
  const double *solution = model->solver()->getColSolution();
  const int *integerVariable = model->integerVariable();
  int best = -1;
  away = 0.0;
  for (int i = 0; i < model->numberIntegers(); i++) {
    const int iColumn = integerVariable[i];
    const double value = solution[iColumn];
    const double distance = fabs(value - floor(value + 0.5));
    if (distance > away) {
      away = distance;
      best = iColumn;
    }
  }
  return best;
}

// The largest row violation at the solver's current solution once the integer
// columns are rounded (continuous columns as they are). Used by chooseBranch()
// for #543.
double roundedRowViolation(const CbcModel *model)
{
  const OsiSolverInterface *solver = model->solver();
  const int numberRows = solver->getNumRows();
  const int numberColumns = solver->getNumCols();
  std::vector< double > x(solver->getColSolution(),
    solver->getColSolution() + numberColumns);
  const int *integerVariable = model->integerVariable();
  for (int i = 0; i < model->numberIntegers(); i++) {
    const int iColumn = integerVariable[i];
    x[iColumn] = floor(x[iColumn] + 0.5);
  }
  std::vector< double > activity(numberRows, 0.0);
  solver->getMatrixByCol()->times(x.data(), activity.data());
  const double *rowLower = solver->getRowLower();
  const double *rowUpper = solver->getRowUpper();
  double worst = 0.0;
  for (int iRow = 0; iRow < numberRows; iRow++) {
    worst = std::max(worst, activity[iRow] - rowUpper[iRow]);
    worst = std::max(worst, rowLower[iRow] - activity[iRow]);
  }
  return worst;
}
} // namespace

/* Encapsulates choosing a variable -
   anyAction: -2 infeasible
              -1 round again
               0 done 

   At the point where chooseBranch is called, we've decided that this problem
   will need to be placed in the live set and we need to choose a branching
   variable.

   Parameters:
     newNode:	the node just created for the active subproblem.
     oldNode:	newNode's parent.
     lastws:	oldNode's basis
     lowerBefore, upperBefore: column bound arrays for oldNode
     cuts:	list of cuts added to newNode.

     resolved:	(o)  set to true if newNode is resolved during processing
     branches:	(o) will be filled in with ... ? Null on entry
*/
int CbcModel::chooseBranch(CbcNode *&newNode, int numberPassesLeft,
  CbcNode *oldNode, OsiCuts &cuts, bool &resolved,
  CoinWarmStartBasis *lastws,
  const double *lowerBefore, const double *upperBefore,
  OsiSolverBranch *&branches)
{
  // Set state of search
  /*
      0 - outside CbcNode
      1 - no solutions
      2 - all heuristic solutions
      3 - a solution reached by branching (could be strong)
      4 - no solution but many nodes
         add 10 if depth >= K
    K is currently hardcoded to 8, a few lines below.

    */
  stateOfSearch_ = 1;
  if (numberSolutions_ > 0) {
    if (numberHeuristicSolutions_ == numberSolutions_)
      stateOfSearch_ = 2;
    else
      stateOfSearch_ = 3;
  }
  if (numberNodes_ > 2 * numberObjects_ + 1000) {
    stateOfSearch_ = 4;
  }
  // stateOfSearch_=3;
  if (currentNode_ && currentNode_->depth() >= 8)
    stateOfSearch_ += 10;
  // printf("STate %d, %d nodes - parent %c - sol %d %d\n",
  // stateOfSearch_,numberNodes_,parentModel_ ? 'Y' :'N',
  // numberSolutions_,numberHeuristicSolutions_);
  int anyAction = -1;
  resolved = false;
  if (newNode->objectiveValue() >= getCutoff())
    anyAction = -2;
  branches = nullptr;
  bool feasible = true;
  int branchingState = -1;
  // Compute "small" change in branch
  int nBranches = intParam_[CbcNumberBranches];
  if (nBranches) {
    double average = dblParam_[CbcSumChange] / static_cast< double >(nBranches);
    dblParam_[CbcSmallChange] = std::max(average * 1.0e-5, dblParam_[CbcSmallestChange]);
    dblParam_[CbcSmallChange] = std::max(dblParam_[CbcSmallChange], 1.0e-8);
  } else {
    dblParam_[CbcSmallChange] = 1.0e-8;
  }
  currentNode_ = newNode; // so can be used elsewhere
  // Remember number of rows to restore at the end of the loop
  int saveNumberRows = solver_->getNumRows();
  // Integer tolerance to restore if it was lowered (see #543 below)
  double saveIntegerTolerance = -1.0;
  /*
      Enough preparation. Get down to the business of choosing a branching
      variable.
    */
  while (anyAction == -1) {
    // Set objective value (not so obvious if NLP etc)
    setObjectiveValue(newNode, oldNode);
    // if (numberPassesLeft<=0)
    // branchingState=1;
    /*
          Is there a CbcBranchDecision object installed? Does it specify a
          chooseVariable method? If not, we're using the old (Cbc) side of the
       branch decision hierarchy.  In quick summary, CbcNode::chooseBranch uses
       strong branching on any objects, while CbcNode::chooseDynamicBranch uses
       dynamic branching, but only on simple integers (-3 is the code for punt
       due to complex objects). Serious bugs remain on the Cbc side,
       particularly in chooseDynamicBranch.
        */
    if (!branchingMethod_ || !branchingMethod_->chooseMethod()) {
      bool doClp = oldNode && (oldNode->depth() % 2) == 1;
      if (!doCutsNow(1))
        doClp = true;
      // doClp = true;
      int testDepth = START_FATHOM;
      // Don't do if many iterations per node
      int totalNodes = numberNodes_ + numberExtraNodes_;
      int totalIterations = numberIterations_ + numberExtraIterations_;
      bool diving = false;
      if ((moreSpecialOptions_ & 33554432) != 0) {
        testDepth = COIN_INT_MAX;
        if (oldNode && (oldNode->depth() == -2 || oldNode->depth() == 4))
          diving = true;
      }
      if (fastNodeDepth_ < 2000000) {
        int nodeThreshold = (stateOfSearch_ < 2) ? 200 : 100; //? 1000 : 250;
        if (totalNodes * 40 < totalIterations || numberNodes_ < nodeThreshold) {
          doClp = false;
        }
      } else {
        // need way to wait a bit after last time ?
        // this is always - need maximumDepth_ in CbcGeneralDepth
        // #define TRY_FATHOM_MANY 1
        int nodeThreshold = (stateOfSearch_ < 2) ? 100 : 100;
#if TRY_FATHOM_MANY == 0
#elif TRY_FATHOM_MANY == 1
        // nodeThreshold = 0;
        totalIterations = 0;
        testDepth = 0;
#elif TRY_FATHOM_MANY == 2
#elif TRY_FATHOM_MANY == 3
#else
        xxxx;
#endif
#ifdef CBC_HAS_NAUTY
        if (rootSymmetryInfo_) {
          testDepth *= 2;
        }
#endif
        if (totalNodes * 100 < totalIterations || numberNodes_ < nodeThreshold) {
          doClp = false;
        } else {
          doClp = true;
        }
      }
      if (oldNode && ((fastNodeDepth_ >= 0 && oldNode->depth() >= testDepth && doClp) || diving) &&
        /*!parentModel_*/ (specialOptions_ & 2048) == 0 && !cuts.sizeRowCuts()) {
        OsiClpSolverInterface *clpSolver = dynamic_cast< OsiClpSolverInterface * >(solver_);
        if (clpSolver) {
          anyAction = newNode->chooseClpBranch(this, oldNode);
          currentNode_ = nullptr;
          if (anyAction != -1)
            break;
        }
      }
      // Deal with funny variables
      if ((moreSpecialOptions2_ & 32768) != 0)
        cleanBounds(solver_, nullptr);
      int save = 0;
      OsiClpSolverInterface *clpSolver = dynamic_cast< OsiClpSolverInterface * >(solver_);
      if (clpSolver && (moreSpecialOptions_ & 4194304) != 0) {
        ClpSimplex *clpSimplex = clpSolver->getModelPtr();
        save = clpSimplex->specialOptions();
        clpSimplex->setSpecialOptions(
          save | 0x11200000); // say is Cbc (and in branch and bound - but save ray)
      }
#ifdef CBC_HAS_NAUTY
      if (symmetryInfo_) {
        CbcNodeInfo *infoX = oldNode ? oldNode->nodeInfo() : nullptr;
        bool worthTrying = false;
        if (infoX) {
          CbcNodeInfo *info = infoX;
          for (int i = 0; i < NTY_BAD_DEPTH; i++) {
            if (!info->parent()) {
              worthTrying = true;
              break;
            }
            info = info->parent();
            if (info->symmetryWorked()) {
              worthTrying = true;
              break;
            }
          }
        } else {
          worthTrying = true;
        }
        if ((moreSpecialOptions2_ & (128 | 256)) == (128 | 256) && currentDepth_ > 5)
          worthTrying = false;
        if (worthTrying) {
          int n = symmetryInfo_->orbitalFixing(solver_);
          if (n) {
#if PRINT_MORE == 0
            if (logLevel() > 1)
              printf("%d orbital fixes\n", n);
#endif
            solver_->resolve();
            if (!isProvenOptimal()) {
              if (logLevel() > 1)
                printf("infeasible after orbital fixing\n");
            }
          }
        }
      } else if (rootSymmetryInfo_) {
        int n = rootSymmetryInfo_->orbitalFixing2(solver_);
        if (n) {
#if PRINT_MORE == 0
          if (logLevel() > 1)
            printf("%d orbital fixes\n", n);
#endif
          solver_->resolve();
          if (!isProvenOptimal()) {
            if (logLevel() > 1)
              printf("infeasible after orbital fixing\n");
          }
        }
      }
#endif
      // double check testSolution_ is correct (especially for parallel)
      memcpy(currentSolution_, solver_->getColSolution(),
        solver_->getNumCols() * sizeof(double));
      testSolution_ = currentSolution_;
      if (numberBeforeTrust_ == 0) {
        anyAction = newNode->chooseBranch(this, oldNode, numberPassesLeft);
      } else {
        anyAction = newNode->chooseDynamicBranch(this, oldNode, branches,
          numberPassesLeft);
        if (anyAction == -3)
          anyAction = newNode->chooseBranch(
            this, oldNode, numberPassesLeft); // dynamic did nothing
      }
      currentNode_ = nullptr;
      if (clpSolver && (moreSpecialOptions_ & 4194304) != 0) {
        ClpSimplex *clpSimplex = clpSolver->getModelPtr();
        clpSimplex->setSpecialOptions(save);
      }
      /*
              We're on the new (Osi) side of the branching hierarchy.
            */
    } else {
      OsiBranchingInformation usefulInfo = usefulInformation();
      anyAction = newNode->chooseOsiBranch(this, oldNode, &usefulInfo, branchingState);
#ifndef SAVE_NODE_INFO
      currentNode_ = nullptr;
#endif
      // branchingState=0;
    }
    if (!oldNode) {
      if (numberUpdateItems_) {
        for (int i = 0; i < numberUpdateItems_; i++) {
          CbcObjectUpdateData *update = updateItems_ + i;
          CbcObject *object = dynamic_cast< CbcObject * >(update->object_);
#ifndef NDEBUG
          bool found = false;
          for (int j = 0; j < numberObjects_; j++) {
            if (update->object_ == object_[j]) {
              found = true;
              break;
            }
          }
          assert(found);
#endif
          if (object)
            object->updateInformation(*update);
        }
        numberUpdateItems_ = 0;
      }
    }
    /*
      #543, #478: no integer is fractional beyond the integer tolerance, but
      the point with the integers rounded can still be infeasible (with big
      coefficients a fractionality of 1e-7 is a large row violation).
      setBestSolution() then rejects it, and the node used to be dropped as
      if it were infeasible, without branching. Branch instead on the integer
      farthest from an integer value: choose again, once, with the tolerance
      below its distance.

      Only when rounding visibly breaks a row (by more than the primal
      tolerance, continuous values as they are) is checkSolution() asked.
      It re-solves continuousSolver_, so calling it for every such node
      would change later searches even where nothing is wrong.
    */
    if (anyAction >= 0 && feasible && saveIntegerTolerance < 0.0
      && !newNode->branchingObject() && newNode->numberUnsatisfied() == 0
      && !(solverCharacteristics_ && solverCharacteristics_->solutionAddsCuts())) {
      double away = 0.0;
      const int iColumn = largestIntegerAway(this, away);
      bool roundedInfeasible = false;
      double primalTolerance = 1.0e-7;
      solver_->getDblParam(OsiPrimalTolerance, primalTolerance);
      if (iColumn >= 0 && continuousSolver_
        && roundedRowViolation(this) > primalTolerance) {
        // Rounding visibly breaks a row. Ask checkSolution(), as
        // setBestSolution() will: it fixes the integers at their rounded
        // values and solves again, unscaled.
        double *candidate = CoinCopyOfArray(solver_->getColSolution(),
          solver_->getNumCols());
        double cutoff = getCutoff();
        if (cutoff < 1.0e30)
          cutoff = std::min(cutoff, bestObjective_);
        roundedInfeasible = checkSolution(cutoff, candidate, 0,
                              newNode->objectiveValue())
          >= 1.0e50;
        delete[] candidate;
      }
      if (roundedInfeasible) {
        if (handler_->logLevel() > 1) {
          char line[200];
          sprintf(line, "Integer solution infeasible once rounded - branching on"
                        " column %d (%.15g)", iColumn,
            solver_->getColSolution()[iColumn]);
          handler_->message(CBC_FPUMP2, messages_) << line << CoinMessageEol;
        }
        saveIntegerTolerance = dblParam_[CbcIntegerTolerance];
        dblParam_[CbcIntegerTolerance] = 0.5 * away;
        anyAction = -1;
      }
    }
    if (solverCharacteristics_ && solverCharacteristics_->solverType() > 2 && // we are in some OA based bab
      feasible && (newNode->numberUnsatisfied() == 0) // solution has become integer feasible during strong branching
    ) {
      // in the present case we need to check here integer infeasibility if the
      // node is not fathomed we will have to do the loop
      // again
      // std::cout<<solver_<<std::endl;

      OsiCuts feasCuts;

      for (int i = 0; i < numberCutGenerators_ && (feasCuts.sizeRowCuts() == 0);
        i++) {
        if (generator_[i]->normal() && (!generator_[i]->needsOptimalBasis() || solver_->basisIsAvailable()))
          generator_[i]->generateCuts(feasCuts, 1 /* = fullscan */, solver_,
            nullptr);
      }
      solver_->applyCuts(feasCuts);

      resolve(solver_);
      double objval = solver_->getObjValue();
      lastHeuristic_ = nullptr;
      // switch off odd stuff if no cuts were found
      int solverType = solverCharacteristics_->solverType();
      if (feasCuts.sizeCuts() == 0 && solverCharacteristics_->solverType() > 2)
        solverCharacteristics_->setSolverType(0);
      setBestSolution(CBC_SOLUTION, objval, solver_->getColSolution());
      solverCharacteristics_->setSolverType(solverType);
      int easy = 2;
      if (!solverCharacteristics_
            ->mipFeasible()) // did we prove that the node could be pruned?
        feasible = false;
      // Reset the bound now
      solverCharacteristics_->setMipBound(-COIN_DBL_MAX);

      solver_->setHintParam(OsiDoInBranchAndCut, true, OsiHintDo, &easy);
      feasible &= resolve(oldNode ? oldNode->nodeInfo() : nullptr, 11) != 0;
      solver_->setHintParam(OsiDoInBranchAndCut, true, OsiHintDo, nullptr);
      resolved = true;
      if (problemFeasibility_->feasible(this, 0) < 0) {
        feasible = false; // pretend infeasible
      }
      if (feasible)
        anyAction = -1;
      else
        anyAction = -2;
    }
    /*
          Yep, false positives for sure. And no easy way to distinguish honest
          infeasibility from `found a solution and tightened objective target.'

          if (onOptimalPath)
          assert (anyAction!=-2); // can be useful but gives false positives on
       strong
          */
    numberPassesLeft--;
    if (numberPassesLeft <= -1) {
      if (!numberLongStrong_ && !numberThreads_)
        messageHandler()->message(CBC_WARNING_STRONG, messages())
          << CoinMessageEol;
      numberLongStrong_++;
    }
    if (anyAction == -1) {
      // can do quick optimality check
      int easy = 2;
      solver_->setHintParam(OsiDoInBranchAndCut, true, OsiHintDo, &easy);
      feasible = resolve(oldNode ? oldNode->nodeInfo() : nullptr, 11) != 0;
      solver_->setHintParam(OsiDoInBranchAndCut, true, OsiHintDo, nullptr);
      resolved = true;
      if (problemFeasibility_->feasible(this, 0) < 0) {
        feasible = false; // pretend infeasible
      }
      if (feasible) {
        // Set objective value (not so obvious if NLP etc)
        setObjectiveValue(newNode, oldNode);
        reducedCostFix();
        if (newNode->objectiveValue() >= getCutoff())
          anyAction = -2;
      } else {
        anyAction = -2;
      }
    }
  }
  if (saveIntegerTolerance >= 0.0)
    dblParam_[CbcIntegerTolerance] = saveIntegerTolerance;
  // A candidate has been found; restore the subproblem.
  if (saveNumberRows < solver_->getNumRows()) {
    // delete rows - but leave solution
    int n = solver_->getNumRows();
    int *del = new int[n - saveNumberRows];
    for (int i = saveNumberRows; i < n; i++)
      del[i - saveNumberRows] = i;
    solver_->deleteRows(n - saveNumberRows, del);
    delete[] del;
  }
  /*
      End main loop to choose a branching variable.
    */
  if (anyAction >= 0) {
    if (resolved) {
      /*
              Used to be that when the node was not fathomed (branching object
         present) the solution was not needed. But that's no longer the case ---
         heuristics are applied, and they may want the solution.
            */
      // bool needValidSolution = (newNode->branchingObject() == NULL) ;
      bool needValidSolution = true;
      takeOffCuts(cuts, needValidSolution, nullptr);
#ifdef CHECK_CUT_COUNTS
      {
        printf("Number of rows after chooseBranch fix (node)"
               "(active only) %d\n",
          numberRowsAtContinuous_ + numberNewCuts_ + numberOldActiveCuts_);
        const CoinWarmStartBasis *debugws = dynamic_cast< const CoinWarmStartBasis * >(solver_->getWarmStart());
        debugws->print();
        delete debugws;
      }
#endif
    }
    {
      OsiBranchingObject *branchingObject = newNode->modifiableBranchingObject();
      CbcGeneralBranchingObject *generalBranch = dynamic_cast< CbcGeneralBranchingObject * >(branchingObject);
      if (generalBranch) {
        int numberProblems = generalBranch->numberSubProblems();
        newNode->setBranchingObject(nullptr);
        CbcNode *newNode2 = nullptr;
        assert(numberProblems);
        int nProbMinus1 = numberProblems - 1;
        lockThread();
        for (int i = 0; i < currentNumberCuts_; i++) {
          if (addedCuts_[i])
            addedCuts_[i]->increment(nProbMinus1);
        }
        unlockThread();
        for (int i = 0; i < numberProblems; i++) {
          double objectiveValue;
          double sumInfeasibilities;
          int numberUnsatisfied;
          generalBranch->state(objectiveValue, sumInfeasibilities,
            numberUnsatisfied, i);
          // printf("node %d obj %g sumI %g numI %i rel depth %d\n",
          // i,objectiveValue,sumInfeasibilities,numberUnsatisfied,
          // generalBranch->subProblem(i)->depth_);
          newNode2 = new CbcNode();
          newNode2->setDepth(generalBranch->subProblem(i)->depth_ + currentDepth_);
          generalBranch->subProblem(i)->apply(solver_, 8); // basis
          newNode2->setNumberUnsatisfied(numberUnsatisfied);
          newNode2->setSumInfeasibilities(sumInfeasibilities);
          newNode2->setGuessedObjectiveValue(objectiveValue);
          newNode2->setObjectiveValue(objectiveValue);
          CbcOneGeneralBranchingObject *object = new CbcOneGeneralBranchingObject(this, generalBranch, i);
          newNode2->setBranchingObject(object);
          assert(lastws->fullBasis());
          newNode2->createInfo(this, oldNode, lastws, lowerBefore, upperBefore,
            numberOldActiveCuts_, numberNewCuts_);
          newNode2->nodeInfo()->initializeInfo(1);
          // newNode2->nodeInfo()->unsetParentBasedData();
          if (i < nProbMinus1) {
            // OsiBranchingObject * object =
            // oldNode->modifiableBranchingObject();
            CbcNodeInfo *nodeInfo = oldNode->nodeInfo();
            // object->incrementNumberBranchesLeft();
            nodeInfo->incrementNumberPointingToThis();
            if (statistics_)
              newNode2->nodeInfo()->setNodeNumber(numberNodes2_);
            // newNode2->nodeInfo()->setNumberBranchesLeft(1);
            newNode2->initializeInfo();
            numberNodes2_++;
            tree_->push(newNode2);
          }
        }
        delete newNode;
        newNode = newNode2;
      } else {
        if (lastws) {
          if (parallelMode() < -1) {
            lastws->fixFullBasis();
          } else {
            if ((specialOptions_ & 8192) == 0)
              assert(lastws->fullBasis());
            else
              lastws->fixFullBasis();
          }
        }
        newNode->createInfo(this, oldNode, lastws, lowerBefore, upperBefore,
          numberOldActiveCuts_, numberNewCuts_);
      }
    }
    if (newNode->numberUnsatisfied()) {
      maximumDepthActual_ = std::max(maximumDepthActual_, newNode->depth());
      // Number of branches is in oldNode!
      newNode->initializeInfo();
      if (cuts.sizeRowCuts()) {
        int initialNumber = ((threadMode_ & 1) == 0) ? 0 : 1000000000;
        lockThread();
        newNode->nodeInfo()->addCuts(cuts, newNode->numberBranches(),
          // whichGenerator_,
          initialNumber);
        unlockThread();
      }
    }
  } else {
    anyAction = -2;
    // Reset bound anyway (no harm if not odd)
    solverCharacteristics_->setMipBound(-COIN_DBL_MAX);
  }
  // May have slipped through i.e. anyAction == 0 and objective above cutoff
  // I think this will screw up cut reference counts if executed.
  // We executed addCuts just above. (lh)
  if (anyAction >= 0) {
    assert(newNode);
    if (newNode->objectiveValue() >= getCutoff()) {
      anyAction = -2; // say bad after all
                      // zap parent nodeInfo
#ifdef COIN_DEVELOP
      printf("zapping3 CbcNodeInfo %x\n", newNode->nodeInfo()->parent());
#endif
      if (newNode->nodeInfo())
        newNode->nodeInfo()->nullParent();
    }
  }
  stateOfSearch_ = 0; // outside chooseBranch
  return anyAction;
}

/*
  Add the conflict cuts discovered by the diving heuristics to the LP.

  Shared by solveWithCuts (via doRootHeuristicsAfterCuts) and doHeuristicsAtRoot,
  which each ran an identical copy of this code. If the schedule produced more
  cuts than conflictMaxCuts(), the cuts are ranked by violation per nonzero at
  the current LP solution and only that many of the best are kept. The LP is
  resolved once anything has been added.
*/
void CbcModel::addDiveConflictCuts(const CbcRootHeuristicSchedule &schedule)
{
  if (schedule.numConflictCuts() <= 0 || !schedule.conflictAutoAdd())
    return;
  const OsiCuts &cuts = schedule.conflictCuts();
  int nTotal = cuts.sizeRowCuts();
  int maxCuts = schedule.conflictMaxCuts();
  int nAdded = 0;
  int totalNz = 0;
  double objBefore = solver_->getObjValue();
  if (nTotal <= maxCuts) {
    for (int i = 0; i < nTotal; i++) {
      solver_->applyRowCuts(1, &cuts.rowCut(i));
      totalNz += cuts.rowCut(i).row().getNumElements();
    }
    nAdded = nTotal;
  } else {
    std::vector<std::pair<double, int>> scored(nTotal);
    const double *sol = solver_->getColSolution();
    for (int i = 0; i < nTotal; i++) {
      const OsiRowCut &c = cuts.rowCut(i);
      double lhs = 0.0;
      for (int k = 0; k < c.row().getNumElements(); k++)
        lhs += c.row().getElements()[k] * sol[c.row().getIndices()[k]];
      scored[i] = {(lhs - c.ub()) / c.row().getNumElements(), i};
    }
    std::sort(scored.begin(), scored.end(), [](const std::pair<double,int> &a, const std::pair<double,int> &b) { return a.first > b.first; });
    nAdded = std::min(nTotal, maxCuts);
    for (int i = 0; i < nAdded; i++) {
      solver_->applyRowCuts(1, &cuts.rowCut(scored[i].second));
      totalNz += cuts.rowCut(scored[i].second).row().getNumElements();
    }
  }
  solver_->resolve();
  double objAfter = solver_->getObjValue();
  if (messageHandler()->logLevel() >= 1)
    printf("  Dive conflict cuts: %d added (avg %.1f nz), bound %.6g → %.6g\n",
      nAdded, (double)totalNz / nAdded, objBefore, objAfter);
}

/*
   For advanced applications you may wish to modify the behavior of Cbc
   e.g. if the solver is a NLP solver then you may not have an exact
   optimum solution at each step.  Information could be built into
   OsiSolverInterface but this is an alternative so that that interface
   does not have to be changed.  If something similar is useful to
   enough solvers then it could be migrated.
   You can also pass in by using solver->setAuxiliaryInfo.
   You should do that if solver is odd - if solver is normal simplex
   then use this
*/
void CbcModel::passInSolverCharacteristics(
  OsiBabSolver *solverCharacteristics)
{
  solverCharacteristics_ = solverCharacteristics;
}
// Generate an OsiBranchingInformation object
OsiBranchingInformation CbcModel::usefulInformation() const
{
  OsiBranchingInformation usefulInfo(solver_, normalSolver(), false);
  // and modify
  usefulInfo.solution_ = testSolution_;
  usefulInfo.integerTolerance_ = dblParam_[CbcIntegerTolerance];
  usefulInfo.hotstartSolution_ = hotstartSolution_;
  usefulInfo.numberSolutions_ = numberSolutions_;
  usefulInfo.numberBranchingSolutions_ = numberSolutions_ - numberHeuristicSolutions_;
  usefulInfo.depth_ = -1;
  return usefulInfo;
}
void CbcModel::setBestSolution(const double *solution, int numberColumns,
  double objectiveValue, bool checkSolution)
{
  // May be odd discontinuities - so only check if asked
  if (checkSolution) {
    assert(numberColumns == solver_->getNumCols());
    double *saveLower = CoinCopyOfArray(solver_->getColLower(), numberColumns);
    double *saveUpper = CoinCopyOfArray(solver_->getColUpper(), numberColumns);
    // Fix integers
    int numberAway = 0;
    for (int i = 0; i < numberColumns; i++) {
      if (solver_->isInteger(i)) {
        double value = solution[i];
        double intValue = floor(value + 0.5);
        if (fabs(value - intValue) > 1.0e-4)
          numberAway++;
        solver_->setColLower(i, intValue);
        solver_->setColUpper(i, intValue);
      }
    }
    // Save basis
    CoinWarmStart *saveBasis = solver_->getWarmStart();
    // Solve
    solver_->initialSolve();
    char printBuffer[200];
    if (numberAway) {
      sprintf(printBuffer,
        "Warning %d integer variables were more than 1.0e-4 away from "
        "integer",
        numberAway);
      messageHandler()->message(CBC_GENERAL, messages())
        << printBuffer << CoinMessageEol;
    }
    bool looksGood = solver_->isProvenOptimal();
    if (looksGood) {
      double direction = solver_->getObjSense();
      double objValue = direction * solver_->getObjValue();
      if (objValue > objectiveValue + 1.0e-8 * (1.0 + fabs(objectiveValue))) {
        sprintf(printBuffer, "Given objective value %g, computed %g",
          trueObjValue(objectiveValue), trueObjValue(objValue));
        messageHandler()->message(CBC_GENERAL, messages())
          << printBuffer << CoinMessageEol;
      }
      // Use this as objective value and solution
      objectiveValue = objValue;
      solution = solver_->getColSolution();
      // Save current basis
      CoinWarmStartBasis *ws = dynamic_cast< CoinWarmStartBasis * >(solver_->getWarmStart());
      assert(ws);
      setBestSolutionBasis(*ws);
      delete ws;
    }
    // Restore basis
    solver_->setWarmStart(saveBasis);
    delete saveBasis;
    // Restore bounds
    solver_->setColLower(saveLower);
    delete[] saveLower;
    solver_->setColUpper(saveUpper);
    delete[] saveUpper;
    // Return if no good
    if (!looksGood) {
      messageHandler()->message(CBC_GENERAL, messages())
        << "Error solution not saved as not feasible" << CoinMessageEol;
      return;
    } else {
      // message
      sprintf(printBuffer, "Solution with objective value %g saved",
        trueObjValue(objectiveValue));
      messageHandler()->message(CBC_GENERAL, messages())
        << printBuffer << CoinMessageEol;
    }
  }
  if (bestSolution_)
    saveExtraSolution(bestSolution_, bestObjective_);
  bestObjective_ = objectiveValue;
  // may be able to change cutoff now
  double cutoff = getCutoff();
  double increment = getDblParam(CbcModel::CbcCutoffIncrement);
  if (cutoff > objectiveValue - increment) {
    cutoff = objectiveValue - increment;
    setCutoff(cutoff);
    // change cutoff as constraint if wanted
    if (cutoffRowNumber_ >= 0) {
      if (solver_->getNumRows() > cutoffRowNumber_) {
        double offset;
        solver_->getDblParam(OsiObjOffset, offset);
        solver_->setRowUpper(cutoffRowNumber_, cutoff + offset);
        if (continuousSolver_ && solver_->getNumCols() > continuousSolver_->getNumCols()) {
          solver_->setRowUpper(cutoffRowNumber_, floor(cutoff) + offset);
          solver_->setRowLower(cutoffRowNumber_, floor(cutoff) + offset);
        }
      }
    }
  }
  int n = std::max(numberColumns, solver_->getNumCols());
  delete[] bestSolution_;
  bestSolution_ = new double[n];
  memset(bestSolution_, 0, n * sizeof(double));
  memcpy(bestSolution_, solution, numberColumns * sizeof(double));
}
/* Do heuristics at root.
   0 - don't delete
   1 - delete
      2 - just delete - don't even use
  Parameter of 2 means what it says --- the routine will do nothing except
  delete the existing heuristics. A feasibility pump is always deleted,
  independent of the parameter value, as it's only useful at the root.

  The routine is called from branchAndBound to process the root node. But it
  will also be called when we've recursed into branchAndBound via smallBaB.
*/
void CbcModel::doHeuristicsAtRoot(int deleteHeuristicsAfterwards)
{

  int numberColumns = getNumCols();
  double *newSolution = new double[numberColumns];
  int i;
  if (deleteHeuristicsAfterwards != 2) {
    /*
          If mode == 1, we delete and recreate here, then delete at the bottom.
       The create/delete part makes sense, but why delete the existing array?
       Seems like it should be preserved and restored.
        */
    if (deleteHeuristicsAfterwards) {
      delete[] usedInSolution_;
      usedInSolution_ = new int[numberColumns];
      CoinZeroN(usedInSolution_, numberColumns);
    }
    double heuristicValue = getCutoff();
    int found = -1; // no solution found
    CbcEventHandler *eventHandler = getEventHandler();
    if (eventHandler)
      eventHandler->setModel(this);
    /*
          currentPassNumber_ is described as `cut pass number'. Again, seems a
       bit cavalier to just change it.

          Whether this has any effect is determined by individual heuristics.
       Typically there will be a check at the front of the solution() routine
       that determines whether it will run or simply return. Root heuristics are
       characterised by node count of 0. In addition, currentPassNumber_ can be
       checked to to limit execution in terms of passes through cut generation /
       heuristic execution in solveWithCuts.
        */

    currentPassNumber_ = 1; // so root heuristics will run
    /*
          A loop to run the heuristics. incrementUsed will mark entries in
          usedInSolution corresponding to variables that are nonzero in the
       solution. CBC_ROUNDING just identifies a message template, not the
       heuristic.
        */
    // Modify based on size etc
    if (!useRootHeuristicSchedule_ && !sppGraspRootSequence_)
      adjustHeuristics();

    // Two-phase root heuristic schedule (parallel by default).
    if (useRootHeuristicSchedule_ || sppGraspRootSequence_) {
      CbcRootHeuristicSchedule schedule(*this);
      schedule.addDefaultDivingConfigs();
      schedule.setSequentialCalls(sppGraspRootSequence_);
      schedule.setPumpGuide(sppGraspPumpGuide_);
      schedule.setPumpOnlyWithoutIncumbent(
        sppGraspFpumpOnlyWithoutIncumbent_);
      schedule.setMaxSolutionsPhase1(sppGraspRootSequence_ ? 2 : 1);
      schedule.setNumThreads(numberThreads_);
      schedule.run('L');
      // Add conflict cuts discovered during diving to the LP
      addDiveConflictCuts(schedule);
      delete[] newSolution;
      return;
    }

    // See if already within allowable gap
    bool exitNow = false;
    for (i = 0; i < numberHeuristics_; i++) {
      if (heuristic_[i]->exitNow(bestObjective_))
        exitNow = true;
    }
    if (!exitNow) {
      if (rootHeurOutput_ && rootHeurOutput_->isActive())
        rootHeurOutput_->onStart();
      /** -1 first time otherwise number of solutions last time */
      int lastSolutionCount = -1;
      while (lastSolutionCount) {
        int thisSolutionCount = 0;
#ifdef CBC_THREAD
        if ((threadMode_ & 4) != 0) {
          typedef struct {
            double solutionValue;
            CbcModel *model;
            double *solution;
            int foundSol;
          } argBundle;
          int chunk;
          if (!numberThreads_)
            chunk = numberHeuristics_;
          else
            chunk = numberThreads_;
          for (int iChunk = 0; iChunk < numberHeuristics_; iChunk += chunk) {
            argBundle *parameters = new argBundle[chunk];
            for (int i = 0; i < chunk; i++)
              parameters[i].model = nullptr;
            int nThisTime = std::min(numberHeuristics_ - iChunk, chunk);
            for (int i = iChunk; i < iChunk + nThisTime; i++) {
              // skip if can't run here
              if (!heuristic_[i]->shouldHeurRun(0))
                continue;
              if (lastSolutionCount > 0 && (heuristic_[i]->switches() & 16) == 0)
                continue; // no point
              parameters[i - iChunk].solutionValue = heuristicValue;
              // Don't want a strategy object
              CbcStrategy *saveStrategy = strategy_;
              strategy_ = nullptr;
              CbcModel *newModel = new CbcModel(*this);
              strategy_ = saveStrategy;
              assert(!newModel->continuousSolver_);
              if (continuousSolver_)
                newModel->continuousSolver_ = continuousSolver_->clone();
              else
                newModel->continuousSolver_ = solver_->clone();
              parameters[i - iChunk].model = newModel;
              parameters[i - iChunk].solution = new double[numberColumns];
              ;
              parameters[i - iChunk].foundSol = 0;
              // newModel->gutsOfCopy(*this,-1);
              for (int j = 0; j < numberHeuristics_; j++)
                delete newModel->heuristic_[j];
              // newModel->heuristic_ = new CbcHeuristic * [1];
              newModel->heuristic_[0] = heuristic_[i]->clone();
              newModel->heuristic_[0]->setModel(newModel);
              newModel->heuristic_[0]->resetModel(newModel);
              newModel->numberHeuristics_ = 1;
            }
            void parallelHeuristics(int numberThreads, int sizeOfData,
              void *argBundle);
            parallelHeuristics(nThisTime, static_cast< int >(sizeof(argBundle)),
              parameters);
            double cutoff = heuristicValue;
            for (int i = 0; i < chunk; i++) {
              if (parameters[i].model) {
                if (parameters[i].foundSol > 0 && parameters[i].solutionValue < heuristicValue) {
                  memcpy(newSolution, parameters[i].solution,
                    numberColumns * sizeof(double));
                  lastHeuristic_ = heuristic_[i + iChunk];
                  double value = parameters[i].solutionValue;
                  setBestSolution(CBC_ROUNDING, value, newSolution);
                  // Double check valid
                  if (getCutoff() < cutoff) {
                    cutoff = getCutoff();
                    heuristicValue = value;
                    heuristic_[i + iChunk]->incrementNumberSolutionsFound();
                    incrementUsed(newSolution);
                    // increment number of solutions so other heuristics can
                    // test
                    thisSolutionCount++;
                    numberHeuristicSolutions_++;
                    found = i + iChunk;
                  }
                }
                if (heuristic_[i + iChunk]->exitNow(bestObjective_) || (parameters[i].model->heuristic(0)->switches() & (1024 + 2048)) == (1024 + 2048))
                  exitNow = true;
                delete[] parameters[i].solution;
                delete parameters[i].model;
              }
            }
            delete[] parameters;
            if (exitNow)
              break;
          }
        } else {
#endif
          int whereFrom = 0;
          // Iterate heuristics in order() (ties keep registration order via
          // a stable sort), restricted to those configured to run at this
          // root moment (rootHooks() 'L' == pre-processed LP solution,
          // before any cuts). Every built-in heuristic defaults to
          // order()==0 and rootHooks()=="LC", so this is a no-op against
          // historical behaviour unless a heuristic explicitly opts out.
          std::vector< int > heurOrder(numberHeuristics_);
          for (int k = 0; k < numberHeuristics_; k++)
            heurOrder[k] = k;
          std::stable_sort(heurOrder.begin(), heurOrder.end(),
            [this](int a, int b) { return heuristic_[a]->order() < heuristic_[b]->order(); });
          for (int k = 0; k < numberHeuristics_; k++) {
            i = heurOrder[k];
            // skip if can't run here
            if (!heuristic_[i]->shouldHeurRun(whereFrom))
              continue;
            if (!heuristic_[i]->runsAtRootHook('L'))
              continue;
            if (lastSolutionCount > 0 && (heuristic_[i]->switches() & 16) == 0)
              continue; // no point
            if (maximumSecondsReached() || eventHappened_) {
              thisSolutionCount = -1000000;
              break;
            }
            // see if heuristic will do anything
            double saveValue = heuristicValue;
            double before = getCurrentSeconds();
            double wallBefore = CoinWallclockTime();
            bool isFPump = (dynamic_cast< CbcHeuristicFPump * >(heuristic_[i]) != nullptr);
            int ifSol = heuristic_[i]->solution(heuristicValue, newSolution);
            if (handler_->logLevel() > 1) {
              char line[100];
              sprintf(line, "Heuristic %s took %g seconds (%s)",
                heuristic_[i]->heuristicName(),
                getCurrentSeconds() - before, ifSol ? "good" : "no good");
              handler_->message(CBC_GENERAL, messages_)
                << line << CoinMessageEol;
            }
            // #define DEBUG_BEST
#ifdef DEBUG_BEST
            FILE *fp = fopen("solution.data", "rb");
            if (!fp && ifSol > 0) {
              int numberColumns = getNumCols();
              fp = fopen("solution.data", "wb");
              printf("Solution data on file solution.data\n");
              size_t numberWritten;
              numberWritten = fwrite(&numberColumns, sizeof(int), 1, fp);
              assert(numberWritten == 1);
              numberWritten = fwrite(&heuristicValue, sizeof(double), 1, fp);
              assert(numberWritten == 1);
              numberWritten = fwrite(newSolution, sizeof(double), numberColumns, fp);
              assert(numberWritten == numberColumns);
              fclose(fp);
            } else if (fp) {
              int numberColumns = getNumCols();
              int numberColumnsX;
              size_t numberRead;
              numberRead = fread(&numberColumnsX, sizeof(int), 1, fp);
              assert(numberRead == 1);
              if (numberColumns == numberColumnsX) {
                numberRead = fread(&heuristicValue, sizeof(double), 1, fp);
                assert(numberRead == 1);
                numberRead = fread(newSolution, sizeof(double), numberColumns, fp);
                assert(numberRead == numberColumns);
                ifSol = 1;
              }
              fclose(fp);
            }
#endif
            if (ifSol > 0) {
              // better solution found
              double currentObjective = bestObjective_;
              CbcHeuristic *saveHeuristic = lastHeuristic_;
              lastHeuristic_ = heuristic_[i];
              setBestSolution(CBC_ROUNDING, heuristicValue, newSolution);
              if (bestObjective_ < currentObjective) {
                thisSolutionCount++;
                heuristic_[i]->incrementNumberSolutionsFound();
                found = i;
                incrementUsed(newSolution);
                // increment number of solutions so other heuristics can test
                //                            numberSolutions_++;
                numberHeuristicSolutions_++;
                if (rootHeurOutput_ && !isFPump)
                  rootHeurOutput_->onHeurResult(heuristic_[i]->heuristicName(),
                    true, trueObjValue(bestObjective_), CoinWallclockTime() - wallBefore);
                else if (rootHeurOutput_ && isFPump)
                  rootHeurOutput_->noteFPSolution(trueObjValue(bestObjective_));
#ifdef HEURISTIC_INFORM
                printf("HEUR %s where %d C\n", lastHeuristic_->heuristicName(),
                  whereFrom);
#endif
                whereFrom |= 8; // say solution found
                if (heuristic_[i]->exitNow(bestObjective_) || numberSolutions_ >= getMaximumSolutions()) {
                  thisSolutionCount = -1000000;
                  break;
                }
                if (eventHandler) {
                  if (!eventHandler->event(
                        CbcEventHandler::heuristicSolution)) {
                    eventHappened_ = true; // exit
                    thisSolutionCount = -1000000;
                    break;
                  }
                }
                double testGap = std::max(dblParam_[CbcAllowableGap],
                  std::max(fabs(bestObjective_),
                    fabs(bestPossibleObjective_))
                    * dblParam_[CbcAllowableFractionGap]);
                if (bestObjective_ - bestPossibleObjective_ < testGap && getCutoffIncrement() >= 0.0 && bestPossibleObjective_ < 1.0e30) {
                  if (bestPossibleObjective_ < getCutoff())
                    stoppedOnGap_ = true;
                  // eventHappened_=true; // stop as fast as possible
                  thisSolutionCount = -1000000;
                  break;
                }
                reducedCostFix();
              } else {
                // NOT better solution
#if CBC_USEFUL_PRINTING > 1
                printf("HEUR %s where %d REJECTED i==%d\n",
                  heuristic_[i]->heuristicName(), whereFrom, i);
#endif
                lastHeuristic_ = saveHeuristic;
                heuristicValue = saveValue;
                if (rootHeurOutput_ && !isFPump)
                  rootHeurOutput_->onHeurResult(heuristic_[i]->heuristicName(),
                    false, 1e30, CoinWallclockTime() - wallBefore);
              }
            } else {
              heuristicValue = saveValue;
              if (rootHeurOutput_ && !isFPump)
                rootHeurOutput_->onHeurResult(heuristic_[i]->heuristicName(),
                  false, 1e30, CoinWallclockTime() - wallBefore);
            }
            if (eventHandler) {
              if (!eventHandler->event(CbcEventHandler::afterHeuristic)) {
                eventHappened_ = true; // exit
                thisSolutionCount = -1000000;
                break;
              }
            }
          }
#ifdef CBC_THREAD
        }
#endif
        if (thisSolutionCount <= 0)
          break;
        lastSolutionCount = thisSolutionCount;
      }
    }
    currentPassNumber_ = 0;
    if (rootHeurOutput_) {
      rootHeurOutput_->onEnd();
      rootHeurOutput_ = nullptr;
    }
    /*
          Did any of the heuristics turn up a new solution? Record it before we
       free the vector. tree_ will not necessarily be a CbcTreeLocal; the main
       model gets a CbcTree by default. CbcTreeLocal actually implements a
       k-neighbourhood search heuristic. This initialises it with a solution and
       creates the k-neighbourhood cut.
        */
    if (found >= 0) {
      CbcTreeLocal *tree = dynamic_cast< CbcTreeLocal * >(tree_);
      if (tree)
        tree->passInSolution(bestSolution_, heuristicValue);
      if (eventHandler) {
        if (!eventHandler->event(CbcEventHandler::solution)) {
          eventHappened_ = true; // exit
        }
      }
    }
  }
  /*
      Cleanup. The feasibility pump heuristic is a root heuristic to look for an
      initial feasible solution. It's had its chance; remove it.

      For modes 1 and 2, all the heuristics are deleted.
    */
  if (!deleteHeuristicsAfterwards) {
    for (i = 0; i < numberHeuristics_; i++) {
      // delete FPump
      CbcHeuristicFPump *pump = dynamic_cast< CbcHeuristicFPump * >(heuristic_[i]);
      if (pump && pump->feasibilityPumpOptions() < 1000000 && (specialOptions_ & 33554432) == 0) {
        delete pump;
        numberHeuristics_--;
        for (int j = i; j < numberHeuristics_; j++)
          heuristic_[j] = heuristic_[j + 1];
      }
    }
  } else {
    // delete all
    for (i = 0; i < numberHeuristics_; i++)
      delete heuristic_[i];
    numberHeuristics_ = 0;
    delete[] heuristic_;
    heuristic_ = nullptr;
    delete[] usedInSolution_;
    usedInSolution_ = nullptr;
  }
  delete[] newSolution;
}
// Zap integer information in problem (may leave object info)
void CbcModel::zapIntegerInformation(bool leaveObjects)
{
  numberIntegers_ = 0;
  delete[] integerVariable_;
  integerVariable_ = nullptr;
  if (!leaveObjects && ownObjects_) {
    int i;
    for (i = 0; i < numberObjects_; i++)
      delete object_[i];
    delete[] object_;
    numberObjects_ = 0;
    object_ = nullptr;
  }
}
// Create C++ lines to get to current state
void CbcModel::generateCpp(FILE *fp, int /*options*/)
{
  // Do cut generators
  int i;
  for (i = 0; i < numberCutGenerators_; i++) {
    CglCutGenerator *generator = generator_[i]->generator();
    std::string name = generator->generateCpp(fp);
    int howOften = generator_[i]->howOften();
    int howOftenInSub = generator_[i]->howOftenInSub();
    int whatDepth = generator_[i]->whatDepth();
    int whatDepthInSub = generator_[i]->whatDepthInSub();
    bool normal = generator_[i]->normal();
    bool atSolution = generator_[i]->atSolution();
    bool whenInfeasible = generator_[i]->whenInfeasible();
    bool timing = generator_[i]->timing();
    fprintf(fp, "3  cbcModel->addCutGenerator(&%s,%d,", name.c_str(), howOften);
    // change name
    name[0] = static_cast< char >(toupper(name[0]));
    fprintf(fp, "\"%s\",%s,%s,%s,%d,%d,%d);\n", name.c_str(),
      normal ? "true" : "false", atSolution ? "true" : "false",
      whenInfeasible ? "true" : "false", howOftenInSub, whatDepth,
      whatDepthInSub);
    fprintf(fp, "3  cbcModel->cutGenerator(%d)->setTiming(%s);\n", i,
      timing ? "true" : "false");
    fprintf(fp, "3  \n");
  }
  for (i = 0; i < numberHeuristics_; i++) {
    CbcHeuristic *heuristic = heuristic_[i];
    heuristic->generateCpp(fp);
    fprintf(fp, "3  \n");
  }
  if (nodeCompare_)
    nodeCompare_->generateCpp(fp);
  tree_->generateCpp(fp);
  CbcModel defaultModel;
  CbcModel *other = &defaultModel;
  int iValue1, iValue2;
  double dValue1, dValue2;
  iValue1 = this->getMaximumNodes();
  iValue2 = other->getMaximumNodes();
  fprintf(fp, "%d  int save_getMaximumNodes = cbcModel->getMaximumNodes();\n",
    iValue1 == iValue2 ? 2 : 1);
  fprintf(fp, "%d  cbcModel->setMaximumNodes(%d);\n",
    iValue1 == iValue2 ? 4 : 3, iValue1);
  fprintf(fp, "%d  cbcModel->setMaximumNodes(save_getMaximumNodes);\n",
    iValue1 == iValue2 ? 7 : 6);
  iValue1 = this->getMaximumSolutions();
  iValue2 = other->getMaximumSolutions();
  fprintf(
    fp,
    "%d  int save_getMaximumSolutions = cbcModel->getMaximumSolutions();\n",
    iValue1 == iValue2 ? 2 : 1);
  fprintf(fp, "%d  cbcModel->setMaximumSolutions(%d);\n",
    iValue1 == iValue2 ? 4 : 3, iValue1);
  fprintf(fp, "%d  cbcModel->setMaximumSolutions(save_getMaximumSolutions);\n",
    iValue1 == iValue2 ? 7 : 6);
  iValue1 = this->numberStrong();
  iValue2 = other->numberStrong();
  fprintf(fp, "%d  int save_numberStrong = cbcModel->numberStrong();\n",
    iValue1 == iValue2 ? 2 : 1);
  fprintf(fp, "%d  cbcModel->setNumberStrong(%d);\n",
    iValue1 == iValue2 ? 4 : 3, iValue1);
  fprintf(fp, "%d  cbcModel->setNumberStrong(save_numberStrong);\n",
    iValue1 == iValue2 ? 7 : 6);
  iValue1 = this->numberBeforeTrust();
  iValue2 = other->numberBeforeTrust();
  fprintf(fp,
    "%d  int save_numberBeforeTrust = cbcModel->numberBeforeTrust();\n",
    iValue1 == iValue2 ? 2 : 1);
  fprintf(fp, "%d  cbcModel->setNumberBeforeTrust(%d);\n",
    iValue1 == iValue2 ? 4 : 3, iValue1);
  fprintf(fp, "%d  cbcModel->setNumberBeforeTrust(save_numberBeforeTrust);\n",
    iValue1 == iValue2 ? 7 : 6);
  iValue1 = this->numberPenalties();
  iValue2 = other->numberPenalties();
  fprintf(fp, "%d  int save_numberPenalties = cbcModel->numberPenalties();\n",
    iValue1 == iValue2 ? 2 : 1);
  fprintf(fp, "%d  cbcModel->setNumberPenalties(%d);\n",
    iValue1 == iValue2 ? 4 : 3, iValue1);
  fprintf(fp, "%d  cbcModel->setNumberPenalties(save_numberPenalties);\n",
    iValue1 == iValue2 ? 7 : 6);
  iValue1 = this->howOftenGlobalScan();
  iValue2 = other->howOftenGlobalScan();
  fprintf(fp,
    "%d  int save_howOftenGlobalScan = cbcModel->howOftenGlobalScan();\n",
    iValue1 == iValue2 ? 2 : 1);
  fprintf(fp, "%d  cbcModel->setHowOftenGlobalScan(%d);\n",
    iValue1 == iValue2 ? 4 : 3, iValue1);
  fprintf(fp, "%d  cbcModel->setHowOftenGlobalScan(save_howOftenGlobalScan);\n",
    iValue1 == iValue2 ? 7 : 6);
  iValue1 = this->printFrequency();
  iValue2 = other->printFrequency();
  fprintf(fp, "%d  int save_printFrequency = cbcModel->printFrequency();\n",
    iValue1 == iValue2 ? 2 : 1);
  fprintf(fp, "%d  cbcModel->setPrintFrequency(%d);\n",
    iValue1 == iValue2 ? 4 : 3, iValue1);
  fprintf(fp, "%d  cbcModel->setPrintFrequency(save_printFrequency);\n",
    iValue1 == iValue2 ? 7 : 6);
  iValue1 = this->getPrintingMode();
  iValue2 = other->getPrintingMode();
  fprintf(fp, "%d  int save_printingMode = cbcModel->getPrintingMode();\n",
    iValue1 == iValue2 ? 2 : 1);
  fprintf(fp, "%d  cbcModel->setPrintingMode(%d);\n",
    iValue1 == iValue2 ? 4 : 3, iValue1);
  fprintf(fp, "%d  cbcModel->setPrintingMode(save_printingMode);\n",
    iValue1 == iValue2 ? 7 : 6);
  iValue1 = this->searchStrategy();
  iValue2 = other->searchStrategy();
  fprintf(fp, "%d  int save_searchStrategy = cbcModel->searchStrategy();\n",
    iValue1 == iValue2 ? 2 : 1);
  fprintf(fp, "%d  cbcModel->setSearchStrategy(%d);\n",
    iValue1 == iValue2 ? 4 : 3, iValue1);
  fprintf(fp, "%d  cbcModel->setSearchStrategy(save_searchStrategy);\n",
    iValue1 == iValue2 ? 7 : 6);
  iValue1 = this->specialOptions();
  iValue2 = other->specialOptions();
  fprintf(fp, "%d  int save_cbcSpecialOptions = cbcModel->specialOptions();\n",
    iValue1 == iValue2 ? 2 : 1);
  fprintf(fp, "%d  cbcModel->setSpecialOptions(%d);\n",
    iValue1 == iValue2 ? 4 : 3, iValue1);
  fprintf(fp, "%d  cbcModel->setSpecialOptions(save_cbcSpecialOptions);\n",
    iValue1 == iValue2 ? 7 : 6);
  iValue1 = this->messageHandler()->logLevel();
  iValue2 = other->messageHandler()->logLevel();
  fprintf(fp,
    "%d  int save_cbcMessageLevel = "
    "cbcModel->messageHandler()->logLevel();\n",
    iValue1 == iValue2 ? 2 : 1);
  fprintf(fp, "%d  cbcModel->messageHandler()->setLogLevel(%d);\n",
    iValue1 == iValue2 ? 4 : 3, iValue1);
  fprintf(
    fp,
    "%d  cbcModel->messageHandler()->setLogLevel(save_cbcMessageLevel);\n",
    iValue1 == iValue2 ? 7 : 6);
  iValue1 = this->getMaximumCutPassesAtRoot();
  iValue2 = other->getMaximumCutPassesAtRoot();
  fprintf(fp,
    "%d  int save_getMaximumCutPassesAtRoot = "
    "cbcModel->getMaximumCutPassesAtRoot();\n",
    iValue1 == iValue2 ? 2 : 1);
  fprintf(fp, "%d  cbcModel->setMaximumCutPassesAtRoot(%d);\n",
    iValue1 == iValue2 ? 4 : 3, iValue1);
  fprintf(
    fp,
    "%d  "
    "cbcModel->setMaximumCutPassesAtRoot(save_getMaximumCutPassesAtRoot);\n",
    iValue1 == iValue2 ? 7 : 6);
  iValue1 = this->getMaximumCutPasses();
  iValue2 = other->getMaximumCutPasses();
  fprintf(
    fp,
    "%d  int save_getMaximumCutPasses = cbcModel->getMaximumCutPasses();\n",
    iValue1 == iValue2 ? 2 : 1);
  fprintf(fp, "%d  cbcModel->setMaximumCutPasses(%d);\n",
    iValue1 == iValue2 ? 4 : 3, iValue1);
  fprintf(fp, "%d  cbcModel->setMaximumCutPasses(save_getMaximumCutPasses);\n",
    iValue1 == iValue2 ? 7 : 6);
  iValue1 = this->getPreferredWay();
  iValue2 = other->getPreferredWay();
  fprintf(fp, "%d  int save_getPreferredWay = cbcModel->getPreferredWay();\n",
    iValue1 == iValue2 ? 2 : 1);
  fprintf(fp, "%d  cbcModel->setPreferredWay(%d);\n",
    iValue1 == iValue2 ? 4 : 3, iValue1);
  fprintf(fp, "%d  cbcModel->setPreferredWay(save_getPreferredWay);\n",
    iValue1 == iValue2 ? 7 : 6);
  dValue1 = this->getMinimumDrop();
  dValue2 = other->getMinimumDrop();
  fprintf(fp, "%d  double save_getMinimumDrop = cbcModel->getMinimumDrop();\n",
    dValue1 == dValue2 ? 2 : 1);
  fprintf(fp, "%d  cbcModel->setMinimumDrop(%g);\n", dValue1 == dValue2 ? 4 : 3,
    dValue1);
  fprintf(fp, "%d  cbcModel->setMinimumDrop(save_getMinimumDrop);\n",
    dValue1 == dValue2 ? 7 : 6);
  dValue1 = this->getIntegerTolerance();
  dValue2 = other->getIntegerTolerance();
  fprintf(fp,
    "%d  double save_getIntegerTolerance = "
    "cbcModel->getIntegerTolerance();\n",
    dValue1 == dValue2 ? 2 : 1);
  fprintf(fp, "%d  cbcModel->setIntegerTolerance(%g);\n",
    dValue1 == dValue2 ? 4 : 3, dValue1);
  fprintf(fp, "%d  cbcModel->setIntegerTolerance(save_getIntegerTolerance);\n",
    dValue1 == dValue2 ? 7 : 6);
  dValue1 = this->getInfeasibilityWeight();
  dValue2 = other->getInfeasibilityWeight();
  fprintf(fp,
    "%d  double save_getInfeasibilityWeight = "
    "cbcModel->getInfeasibilityWeight();\n",
    dValue1 == dValue2 ? 2 : 1);
  fprintf(fp, "%d  cbcModel->setInfeasibilityWeight(%g);\n",
    dValue1 == dValue2 ? 4 : 3, dValue1);
  fprintf(
    fp,
    "%d  cbcModel->setInfeasibilityWeight(save_getInfeasibilityWeight);\n",
    dValue1 == dValue2 ? 7 : 6);
  dValue1 = this->getCutoffIncrement();
  dValue2 = other->getCutoffIncrement();
  fprintf(
    fp,
    "%d  double save_getCutoffIncrement = cbcModel->getCutoffIncrement();\n",
    dValue1 == dValue2 ? 2 : 1);
  fprintf(fp, "%d  cbcModel->setCutoffIncrement(%g);\n",
    dValue1 == dValue2 ? 4 : 3, dValue1);
  fprintf(fp, "%d  cbcModel->setCutoffIncrement(save_getCutoffIncrement);\n",
    dValue1 == dValue2 ? 7 : 6);
  dValue1 = this->getAllowableGap();
  dValue2 = other->getAllowableGap();
  fprintf(fp,
    "%d  double save_getAllowableGap = cbcModel->getAllowableGap();\n",
    dValue1 == dValue2 ? 2 : 1);
  fprintf(fp, "%d  cbcModel->setAllowableGap(%g);\n",
    dValue1 == dValue2 ? 4 : 3, dValue1);
  fprintf(fp, "%d  cbcModel->setAllowableGap(save_getAllowableGap);\n",
    dValue1 == dValue2 ? 7 : 6);
  dValue1 = this->getAllowableFractionGap();
  dValue2 = other->getAllowableFractionGap();
  fprintf(fp,
    "%d  double save_getAllowableFractionGap = "
    "cbcModel->getAllowableFractionGap();\n",
    dValue1 == dValue2 ? 2 : 1);
  fprintf(fp, "%d  cbcModel->setAllowableFractionGap(%g);\n",
    dValue1 == dValue2 ? 4 : 3, dValue1);
  fprintf(
    fp,
    "%d  cbcModel->setAllowableFractionGap(save_getAllowableFractionGap);\n",
    dValue1 == dValue2 ? 7 : 6);
  dValue1 = this->getMaximumSeconds();
  dValue2 = other->getMaximumSeconds();
  fprintf(
    fp,
    "%d  double save_cbcMaximumSeconds = cbcModel->getMaximumSeconds();\n",
    dValue1 == dValue2 ? 2 : 1);
  fprintf(fp, "%d  cbcModel->setMaximumSeconds(%g);\n",
    dValue1 == dValue2 ? 4 : 3, dValue1);
  fprintf(fp, "%d  cbcModel->setMaximumSeconds(save_cbcMaximumSeconds);\n",
    dValue1 == dValue2 ? 7 : 6);
}
// So we can use osiObject or CbcObject during transition
void getIntegerInformation(const OsiObject *object, double &originalLower,
  double &originalUpper)
{
  const CbcSimpleInteger *integerObject = dynamic_cast< const CbcSimpleInteger * >(object);
  if (integerObject) {
    // get original bounds
    originalLower = integerObject->originalLowerBound();
    originalUpper = integerObject->originalUpperBound();
  } else {
    const OsiSimpleInteger *integerObject = dynamic_cast< const OsiSimpleInteger * >(object);
    assert(integerObject);
    // get original bounds
    originalLower = integerObject->originalLowerBound();
    originalUpper = integerObject->originalUpperBound();
  }
}
// Set original columns as created by preprocessing
void CbcModel::setOriginalColumns(const int *originalColumns, int numberGood)
{
  delete[] originalColumns_;
  if (!originalColumns) {
    originalColumns_ = nullptr;
    return;
  }
  int numberColumns = getNumCols();
  originalColumns_ = new int[numberColumns];
  int numberCopy = std::min(numberColumns, numberGood);
  memcpy(originalColumns_, originalColumns, numberCopy * sizeof(int));
  for (int i = numberCopy; i < numberColumns; i++)
    originalColumns_[i] = -1;
}
// Set the cut modifier method
void CbcModel::setCutModifier(CbcCutModifier *modifier)
{
  delete cutModifier_;
  cutModifier_ = modifier->clone();
}
/* Set the cut modifier method
 */
void CbcModel::setCutModifier(CbcCutModifier &modifier)
{
  delete cutModifier_;
  cutModifier_ = modifier.clone();
}
/* Set the branching ranker (CbcModel takes ownership).
 */
void CbcModel::setBranchingRanker(CbcBranchingRanker *ranker)
{
  delete branchingRanker_;
  branchingRanker_ = ranker;
}
/* Do one node - broken out for clarity?
   also for parallel (when baseModel!=this)
   Returns 1 if solution found
   node NULL on return if no branches left
   newNode NULL if no new node created
*/
int CbcModel::doOneNode(CbcModel *baseModel, CbcNode *&node,
  CbcNode *&newNode)
{
  int foundSolution = 0;
  int saveNumberCutGenerators = numberCutGenerators_;
#ifdef SAVE_NODE_INFO
  // Save parent node (for user)
  parentNode_ = node;
#endif
  if ((moreSpecialOptions_ & 33554432) != 0 && (specialOptions_ & 2048) == 0) {
    if (node && (node->depth() == -2 || node->depth() == 4))
      numberCutGenerators_ = 0; // so can dive and branch
  }
  currentNode_ = node; // so can be accessed elsewhere
  double bestObjective = bestObjective_;
  numberUpdateItems_ = 0;
  // Say not on optimal path
  bool onOptimalPath = false;
#ifdef CHECK_NODE
  printf("Node %x popped from tree - %d left, %d count\n", node,
    node->nodeInfo()->numberBranchesLeft(),
    node->nodeInfo()->numberPointingToThis());
  printf("\tdepth = %d, z =  %g, unsat = %d\n", // var = %d.\n",
    node->depth(), node->objectiveValue(), node->numberUnsatisfied());
  // node->columnNumber()) ;
#endif

  /*
      Rebuild the subproblem for this node:	 Call addCuts() to adjust the
     model to recreate the subproblem for this node (set proper variable bounds,
     add cuts, create a basis).  This may result in the problem being fathomed
     by bound or infeasibility. Returns 1 if node is fathomed. Execute the
     current arm of the branch: If the problem survives, save the resulting
     variable bounds and call branch() to modify variable bounds according to
     the current arm of the branching object. If we're processing the final arm
     of the branching object, flag the node for removal from the live set.
    */
  /*
      Used to generate bound edits for CbcPartialNodeInfo.
    */
  int numberColumns = getNumCols();
  double *lowerBefore = new double[numberColumns];
  double *upperBefore = new double[numberColumns];
  if (parallelMode() >= 0)
    newNode = nullptr;
  else
    newNode = new CbcNode();
  bool feasible = true;
  CoinWarmStartBasis *lastws = new CoinWarmStartBasis();
  lockThread();
  // point to genuine ones
  // int save1 = maximumNumberCuts_;
  // maximumNumberCuts_ = baseModel->maximumNumberCuts_;
  // addedCuts_ = baseModel->addedCuts_;
  if (parallelMode() >= 0) {
    maximumDepth_ = baseModel->maximumDepth_;
    walkback_ = baseModel->walkback_;
    lastNodeInfo_ = baseModel->lastNodeInfo_;
    lastNumberCuts_ = baseModel->lastNumberCuts_;
    lastCut_ = baseModel->lastCut_;
    lastNumberCuts2_ = baseModel->lastNumberCuts2_;
  }
  int save2 = maximumDepth_;
  int retCode = addCuts(node, lastws);
#ifdef SWITCH_VARIABLES
  fixAssociated(solver_, 0);
#endif
  // if (save1<maximumNumberCuts_) {
  // increased
  // baseModel->maximumNumberCuts_ = maximumNumberCuts_;
  // baseModel->addedCuts_ = addedCuts_;
  //}
  if (parallelMode() >= 0 && save2 < maximumDepth_) {
    // increased
    baseModel->maximumDepth_ = maximumDepth_;
    baseModel->walkback_ = walkback_;
    baseModel->lastNodeInfo_ = lastNodeInfo_;
    baseModel->lastNumberCuts_ = lastNumberCuts_;
    baseModel->lastCut_ = lastCut_;
    baseModel->lastNumberCuts2_ = lastNumberCuts2_;
  }
  int branchesLeft = 0;
  if (!retCode) {
    unlockThread();
    int i;
    const double *lower = getColLower();
    const double *upper = getColUpper();
    for (i = 0; i < numberColumns; i++) {
      lowerBefore[i] = lower[i];
      upperBefore[i] = upper[i];
    }
    if ((solverCharacteristics_->extraCharacteristics() & 2) != 0) {
      solverCharacteristics_->setBeforeLower(lowerBefore);
      solverCharacteristics_->setBeforeUpper(upperBefore);
    }
    lockThread();
    assert(node->objectiveValue() < 1.0e200);
    if (messageHandler()->logLevel() > 2)
      node->modifiableBranchingObject()->print();
    if (branchingMethod_ && branchingMethod_->chooseMethod()) {
      branchesLeft = node->branch(solver_); // new way
    } else {
      // old way so need to cheat
      OsiBranchingObject *branch2 = node->modifiableBranchingObject();
#ifndef NDEBUG
      CbcBranchingObject *branch = dynamic_cast< CbcBranchingObject * >(branch2);
      assert(branch);
#else
      CbcBranchingObject *branch = static_cast< CbcBranchingObject * >(branch2);
#endif
#if 1
      branch->setModel(this);
      branchesLeft = node->branch(nullptr); // old way
#else
      branchesLeft = node->branch(solver_);
#endif
      if (parallelMode() >= 0)
        branch->setModel(baseModel);
    }
    assert(branchesLeft == node->nodeInfo()->numberBranchesLeft());
    if (parallelMode() > 0) {
      assert(masterThread_);
      assert(node->nodeInfo());
      node->nodeInfo()->increment();
      unlockThread();
    }
    if ((specialOptions_ & 1) != 0) {
      /*
            This doesn't work as intended --- getRowCutDebugger will return null
            unless the current feasible solution region includes the optimal
         solution that RowCutDebugger knows. There's no way to tell inactive
         from off the optimal path.
            */
      const OsiRowCutDebugger *debugger = solver_->getRowCutDebugger();
      if (debugger) {
        onOptimalPath = true;
        printf("On optimal path\n");
      }
      // Diagnostic: print every column whose bounds changed as a direct
      // result of this branch() call (compared to lowerBefore/upperBefore,
      // captured just above before branch() ran), tagged with whether that
      // column matches the branch's own reported variable. This lets us
      // tell apart "the branch itself set this bound" (expected) from
      // "something else (implication/probing inside branch(), a coupled
      // branching object, etc.) tightened OTHER columns too" (worth
      // investigating if it ever excludes the known solution).
      {
        const double *lowerAfterBranch = solver_->getColLower();
        const double *upperAfterBranch = solver_->getColUpper();
        const CbcBranchingObject *cbcBranchObj =
          dynamic_cast< const CbcBranchingObject * >(node->branchingObject());
        int branchVar = cbcBranchObj ? cbcBranchObj->variable() : -1;
        for (int jb = 0; jb < numberColumns; jb++) {
          if (lowerAfterBranch[jb] != lowerBefore[jb] || upperAfterBranch[jb] != upperBefore[jb]) {
            printf("[branch-bound-diff] node=%d branchVar=%d col %d (%s) "
                   "[%.10g,%.10g] -> [%.10g,%.10g]\n",
              numberNodes_ + numberExtraNodes_,
              branchVar,
              jb, solver_->getColName(jb).c_str(),
              lowerBefore[jb], upperBefore[jb], lowerAfterBranch[jb], upperAfterBranch[jb]);
          }
        }
      }
    }

    // Node-level bound propagation: propagate bound changes from
    // branching to detect infeasibility or fix additional variables.
    if (nodeBoundProp_ && feasible && !maximumSecondsReached()) {
      int depth = node->depth();
      if (depth >= nodeBoundPropMinDepth_
        && depth <= nodeBoundPropMaxDepth_
        && (depth % nodeBoundPropDepthInterval_) == 0) {
        CbcBoundPropagation bp;
        // Pass remaining wall-clock budget so BP cannot outlast the global
        // time limit.  (startTime=CoinGetTimeOfDay(); limit=remaining seconds)
        const double bpRemaining = std::max(getMaximumSeconds() - getCurrentSeconds(), 1.0);
        const int bpLogLevel = handler_->logLevel();
        if (bpLogLevel > 1) {
          fprintf(stdout, "  [nodeBoundProp] START node=%d depth=%d t=%.1fs "
                           "budget=%.1fs\n",
            numberNodes_, depth, getCurrentSeconds(), bpRemaining);
          fflush(stdout);
        }
        // Previously logLevel was hardcoded to 0 here, so per-node bound
        // propagation ran completely silently (no start message, and its
        // internal end-of-round/end-of-run messages were suppressed too).
        // This made it impossible to tell from the log whether a stall was
        // happening inside nodeBoundProp or elsewhere. However, at the
        // normal solve verbosity (logLevel <= 1) the per-node summary line
        // ("Bound tightening: N bounds tightened (M fixed) in T s.") is
        // pure noise since it repeats for every node visited inside B&B.
        // Only forward the real log level (enabling that summary and the
        // per-round messages) once the user has asked for the extra detail
        // (logLevel > 1), matching the threshold used for the START/END
        // markers above.
        const int bpRunLogLevel = (bpLogLevel > 1) ? bpLogLevel : 0;
        feasible = bp.run(solver_, nullptr, bpRunLogLevel,
            CbcBoundPropagation::Fixpoint, 0,
            true, bpRemaining, CoinGetTimeOfDay());
        if (bpLogLevel > 1) {
          fprintf(stdout, "  [nodeBoundProp] END   node=%d depth=%d t=%.1fs\n",
            numberNodes_, depth, getCurrentSeconds());
          fflush(stdout);
        }
      }
    }

    /*
          Reoptimize, possibly generating cuts and/or using heuristics to find
          solutions.  Cut reference counts are unaffected unless we lose
       feasibility, in which case solveWithCuts() will make the adjustment.
        */
    phase_ = 2;
    OsiCuts cuts;
    int saveNumber = numberIterations_;
    if (solverCharacteristics_->solutionAddsCuts()) {
      int returnCode = resolve(node ? node->nodeInfo() : nullptr, 1);
      feasible = returnCode != 0;
      if (feasible) {
        int iObject;
        int numberUnsatisfied = 0;
        memcpy(currentSolution_, solver_->getColSolution(),
          numberColumns * sizeof(double));
        // point to useful information
        OsiBranchingInformation usefulInfo = usefulInformation();

        for (iObject = 0; iObject < numberObjects_; iObject++) {
          double infeasibility = object_[iObject]->checkInfeasibility(&usefulInfo);
          if (infeasibility)
            numberUnsatisfied++;
        }
        if (returnCode > 0) {
          if (numberUnsatisfied) {
            feasible = solveWithCuts(cuts, maximumCutPasses_, node);
          } else {
            // may generate cuts and turn the solution
            // to an infeasible one
            feasible = solveWithCuts(cuts, 1, node);
          }
        }
        // check extra info on feasibility
        if (!solverCharacteristics_->mipFeasible()) {
          feasible = false;
          solverCharacteristics_->setMipBound(-COIN_DBL_MAX);
        }
      }
    } else {
      // normal
      if (false) {
        const double *lower = solver_->getColLower();
        const double *upper = solver_->getColUpper();
        printf("STATE before solve\n");
        for (int i = 0; i < 100; i++)
          if (lower[i] || !upper[i])
            printf("%d fixed to %g\n", i, lower[i]);
      }
      OsiClpSolverInterface *clpSolver = dynamic_cast< OsiClpSolverInterface * >(solver_);
      if ((clpSolver || (specialOptions_ & 16384) != 0) && fastNodeDepth_ < -1 && (specialOptions_ & 2048) == 0) {
#define FATHOM_BIAS -2
        if (numberNodes_ == 1) {
          int numberNodesBeforeFathom = 500;
          if (fastNodeDepth_ < -1000001) {
            numberNodesBeforeFathom = (-fastNodeDepth_) / 1000000;
            numberNodesBeforeFathom = 250 * numberNodesBeforeFathom;
          }
#ifdef COIN_DEVELOP
          int fastNodeDepth1 = -fastNodeDepth_ % 1000000;
          printf("initial depth %d after %d nodes\n",
            FATHOM_BIAS + fastNodeDepth1, numberNodesBeforeFathom);
#endif
        }
        // #endif
        ClpNodeStuff stuff;
        ClpNodeStuff *info = &stuff;
        /*
                  Used to generate bound edits for CbcPartialNodeInfo.
                */
        // double * lowerBefore = NULL;
        // double * upperBefore = NULL;
        int fastNodeDepth1 = -fastNodeDepth_ % 1000000;
        int numberNodesBeforeFathom = 500;
        if (fastNodeDepth_ < -1000001) {
          numberNodesBeforeFathom = (-fastNodeDepth_) / 1000000;
          numberNodesBeforeFathom = 100 * numberNodesBeforeFathom;
        }
        int go_fathom = FATHOM_BIAS + fastNodeDepth1;
        if ((specialOptions_ & 16384) != 0)
          numberNodesBeforeFathom = 0;
        if (node->depth() >= go_fathom && (specialOptions_ & 2048) == 0
          // if (node->depth()>=FATHOM_BIAS-fastNodeDepth_&&!parentModel_
          && numberNodes_ >= numberNodesBeforeFathom && !hotstartSolution_) {
#ifndef CBC_HAS_OSICPX
          specialOptions_ &= ~16384;
#endif
          if ((specialOptions_ & 16384) == 0) {
            info->integerTolerance_ = getIntegerTolerance();
            info->integerIncrement_ = getCutoffIncrement();
            info->numberBeforeTrust_ = numberBeforeTrust_;
            info->stateOfSearch_ = 1;
            if (numberSolutions_ > 0) {
              info->stateOfSearch_ = 3;
            }
            if (numberNodes_ > 2 * numberObjects_ + 1000) {
              info->stateOfSearch_ = 4;
            }
            // try this
            info->stateOfSearch_ = stateOfSearch_;
            // Compute "small" change in branch
            int nBranches = intParam_[CbcNumberBranches];
            if (nBranches) {
              double average = dblParam_[CbcSumChange] / static_cast< double >(nBranches);
              info->smallChange_ = std::max(average * 1.0e-5, dblParam_[CbcSmallestChange]);
              info->smallChange_ = std::max(info->smallChange_, 1.0e-8);
            } else {
              info->smallChange_ = 1.0e-8;
            }
            double *down = new double[numberIntegers_];
            double *up = new double[numberIntegers_];
            int *priority = new int[numberIntegers_];
            int *numberDown = new int[numberIntegers_];
            int *numberUp = new int[numberIntegers_];
            int *numberDownInfeasible = new int[numberIntegers_];
            int *numberUpInfeasible = new int[numberIntegers_];
            fillPseudoCosts(down, up, priority, numberDown, numberUp,
              numberDownInfeasible, numberUpInfeasible);
            ClpSimplex *simplex = clpSolver->getModelPtr();
            double *saveLower = CoinCopyOfArray(solver_->getColLower(), numberColumns);
            double *saveUpper = CoinCopyOfArray(solver_->getColUpper(), numberColumns);
            info->fillPseudoCosts(down, up, priority, numberDown, numberUp,
              numberDownInfeasible, numberUpInfeasible,
              numberIntegers_);
            info->presolveType_ = 1;
            // for reduced costs and duals
            info->solverOptions_ |= 7;
            delete[] down;
            delete[] up;
            delete[] numberDown;
            delete[] priority;
            delete[] numberUp;
            delete[] numberDownInfeasible;
            delete[] numberUpInfeasible;
            bool takeHint;
            OsiHintStrength strength;
            solver_->getHintParam(OsiDoReducePrint, takeHint, strength);
            // printf("mod cutoff %g solver %g offset %g\n",
            //   getCutoff(),simplex->dualObjectiveLimit(),simplex->objectiveOffset());
            int saveLevel = simplex->logLevel();
            if (strength != OsiHintIgnore && takeHint && saveLevel == 1)
              simplex->setLogLevel(0);
            clpSolver->setBasis();
            int perturbation = simplex->perturbation();
            if ((specialOptions_ & 131072) != 0) {
              // assert (perturbation == 100);
              simplex->setPerturbation(50);
            }
            int saveMoreOptions = simplex->moreSpecialOptions();
            int flags = (moreSpecialOptions_ >> 18) & 3;
            simplex->setMoreSpecialOptions(saveMoreOptions | flags << 11);
#ifndef NO_FATHOM_PRINT
            info->startingDepth_ = node->depth();
            info->nodeCalled_ = numberNodes_;
            info->handler_ = handler_;
#endif
            feasible = simplex->fathom(info) != 0;
            simplex->setMoreSpecialOptions(saveMoreOptions);
            simplex->setPerturbation(perturbation);
            incrementExtra(info->numberNodesExplored_, info->numberIterations_);
            // ClpSimplexOther::crunch() (called from fathom(), with
            // tightenBounds true) can permanently tighten simplex's own
            // columnLower_/columnUpper_ based on reduced-cost bound
            // tightening computed for THIS node's local bounds. Those
            // tightened bounds are only valid within this node's subtree;
            // if left in place they silently and incorrectly restrict every
            // other branch/node explored afterwards, corrupting the search
            // (observed to cause proven-optimal objectives worse than the
            // true optimum). Always restore the original bounds here.
            solver_->setColLower(saveLower);
            solver_->setColUpper(saveUpper);
            char general[200];
            int fathomStatus = info->nNodes_;
            if (feasible)
              fathomStatus = 1;
            sprintf(general, "fathom took %d nodes, %d iterations - status %d",
              info->numberNodesExplored_, info->numberIterations_,
              fathomStatus);
            messageHandler()->message(CBC_FPUMP2, messages())
              << general << CoinMessageEol;
            if ((info->numberNodesExplored_ > 50000 || (info->numberNodesExplored_ > 10000 && (moreSpecialOptions_ & 2048) == 0))
              && (moreSpecialOptions_ & 524288) == 0 && info->nNodes_ >= 0) {
              fastNodeDepth_--;
#ifndef NO_FATHOM_PRINT
              if ((moreSpecialOptions_ & 262144) != 0)
                handler_->message(CBC_FATHOM_CHANGE, messages_)
                  << FATHOM_BIAS - fastNodeDepth_ << CoinMessageEol;
#endif
#if CBC_USEFUL_PRINTING > 0
              printf(">10000 - depth now %d so at depth >= %d\n",
                fastNodeDepth_, FATHOM_BIAS - fastNodeDepth_);
#endif
            }
            if (info->nNodes_ < 0) {
              // we gave up
              // abort();
              fastNodeDepth_ -= 2;
              if (info->nNodes_ == -99)
                fastNodeDepth_ = -1; // switch off
#ifndef NO_FATHOM_PRINT
              if ((moreSpecialOptions_ & 262144) != 0)
                handler_->message(CBC_FATHOM_CHANGE, messages_)
                  << FATHOM_BIAS - fastNodeDepth_ << CoinMessageEol;
#endif
#if CBC_USEFUL_PRINTING > 0
              printf("gave up fastNodeDepth now %d - so at depth >= %d\n",
                fastNodeDepth_, FATHOM_BIAS - fastNodeDepth_);
#endif
              if (feasible) {
                // Save bounds round bestSolution
                // double * saveLower = CoinCopyOfArray(solver_->getColLower(),
                //			     numberColumns);
                // double * saveUpper = CoinCopyOfArray(solver_->getColUpper(),
                //			     numberColumns);
                clpSolver->setWarmStart(nullptr);
                // try and do solution
                double value = simplex->objectiveValue();
                double *newSolution = CoinCopyOfArray(
                  simplex->primalColumnSolution(), numberColumns);
                double saveBest = bestObjective_;
                setBestSolution(CBC_STRONGSOL, value, newSolution);
                delete[] newSolution;
                if (bestObjective_ == saveBest) {
                  if ((specialOptions_ & 1) != 0)
                    printf("small was feasible now just infeasible! - depths "
                           "%d %d\n",
                      node->depth(), fastNodeDepth_);
                  fastNodeDepth_ = -1; // switch off
                  solver_->setColLower(saveLower);
                  solver_->setColUpper(saveUpper);
                }
              }
              // say feasible so will redo node
              feasible = true;
            } else {
              if (feasible) {
                clpSolver->setWarmStart(nullptr);
                // try and do solution
                double value = simplex->objectiveValue();
                double *newSolution = CoinCopyOfArray(
                  simplex->primalColumnSolution(), numberColumns);
                double saveBest = bestObjective_;
                setBestSolution(CBC_STRONGSOL, value, newSolution);
                // in case of inaccuracy
                simplex->setObjectiveValue(
                  std::max(bestObjective_, simplex->objectiveValue()));
                delete[] newSolution;
                if (bestObjective_ == saveBest) {
                  if (value > saveBest) {
                    if ((specialOptions_ & 1) != 0)
                      printf("small was feasible now just infeasible! - depths "
                             "%d %d\n",
                        node->depth(), fastNodeDepth_);
                    fastNodeDepth_ = -1; // switch off
                    solver_->setColLower(saveLower);
                    solver_->setColUpper(saveUpper);
                  } else {
                    // due to scaling etc got back to equal best solution
                    if ((specialOptions_ & 1) != 0)
                      printf("small was feasible == previous! - depths "
                             "%d %d\n",
                        node->depth(), fastNodeDepth_);
                  }
                }
              }
              // update pseudo costs
              double smallest = 1.0e50;
              double largest = -1.0;
              for (int i = 0; i < numberIntegers_; i++) {
                CbcSimpleIntegerDynamicPseudoCost *obj = dynamic_cast< CbcSimpleIntegerDynamicPseudoCost * >(
                  object_[i]);
                if (!obj)
                  continue;
                assert(obj->columnNumber() == integerVariable_[i]);
                if (info->numberUp_[i] > 0) {
                  if (info->downPseudo_[i] > largest)
                    largest = info->downPseudo_[i];
                  if (info->downPseudo_[i] < smallest)
                    smallest = info->downPseudo_[i];
                  if (info->upPseudo_[i] > largest)
                    largest = info->upPseudo_[i];
                  if (info->upPseudo_[i] < smallest)
                    smallest = info->upPseudo_[i];
                  obj->updateAfterMini(
                    info->numberDown_[i], info->numberDownInfeasible_[i],
                    info->downPseudo_[i], info->numberUp_[i],
                    info->numberUpInfeasible_[i], info->upPseudo_[i]);
                }
              }
              // printf("range of costs %g to %g\n",smallest,largest);
            }
            delete[] saveLower;
            delete[] saveUpper;
            simplex->setLogLevel(saveLevel);
#if defined(CBC_HAS_OSICPX) && defined(CBC_HAS_CPLEX)
          } else {
            // try cplex
            OsiCpxSolverInterface cpxSolver;
            double direction = clpSolver->getObjSense();
            cpxSolver.setObjSense(direction);
            // load up cplex
            const CoinPackedMatrix *matrix = clpSolver->getMatrixByCol();
            const double *rowLower = clpSolver->getRowLower();
            const double *rowUpper = clpSolver->getRowUpper();
            const double *columnLower = clpSolver->getColLower();
            const double *columnUpper = clpSolver->getColUpper();
            const double *objective = clpSolver->getObjCoefficients();
            cpxSolver.loadProblem(*matrix, columnLower, columnUpper, objective,
              rowLower, rowUpper);
            double *setSol = new double[numberIntegers_];
            int *setVar = new int[numberIntegers_];
            // cplex doesn't know about objective offset
            double offset = clpSolver->getModelPtr()->objectiveOffset();
            for (int i = 0; i < numberIntegers_; i++) {
              int iColumn = integerVariable_[i];
              cpxSolver.setInteger(iColumn);
              if (bestSolution_) {
                setSol[i] = bestSolution_[iColumn];
                setVar[i] = iColumn;
              }
            }
            CPXENVptr env = cpxSolver.getEnvironmentPtr();
            CPXLPptr lpPtr = cpxSolver.getLpPtr(OsiCpxSolverInterface::KEEPCACHED_ALL);
            cpxSolver.switchToMIP();
            if (bestSolution_) {
              int zero = 0;
              CPXaddmipstarts(env, lpPtr, 1, numberIntegers_, &zero, setVar,
                setSol, nullptr, nullptr);
            }
            if (getCutoff() < 1.0e50) {
              double useCutoff = getCutoff() + offset;
              if (bestObjective_ < 1.0e50)
                useCutoff = bestObjective_ + offset + 1.0e-7;
              cpxSolver.setDblParam(OsiDualObjectiveLimit,
                useCutoff * direction);
              if (direction > 0.0)
                CPXsetdblparam(env, CPX_PARAM_CUTUP, useCutoff); // min
              else
                CPXsetdblparam(env, CPX_PARAM_CUTLO, useCutoff); // max
            }
            CPXsetdblparam(env, CPX_PARAM_EPGAP,
              dblParam_[CbcAllowableFractionGap]);
            delete[] setSol;
            delete[] setVar;
            if (offset) {
              char printBuffer[200];
              sprintf(printBuffer,
                "Add %g to all Cplex messages for true objective",
                -offset);
              messageHandler()->message(CBC_GENERAL, messages())
                << printBuffer << CoinMessageEol;
              cpxSolver.setDblParam(OsiObjOffset, offset);
            }
            cpxSolver.branchAndBound();
            numberExtraNodes_ += CPXgetnodecnt(env, lpPtr);
            numberExtraIterations_ += CPXgetmipitcnt(env, lpPtr);
            double value = cpxSolver.getObjValue() * direction;
            if (cpxSolver.isProvenOptimal() && value <= getCutoff()) {
              feasible = true;
              clpSolver->setWarmStart(nullptr);
              // try and do solution
              double *newSolution = CoinCopyOfArray(cpxSolver.getColSolution(), getNumCols());
              setBestSolution(CBC_STRONGSOL, value, newSolution);
              delete[] newSolution;
            }
#endif
          }
        }
      }
      if (feasible) {
        // int numberPasses = doCutsNow(1) ? maximumCutPasses_ : 0;
        int numberPasses = /*doCutsNow(1) ?*/ maximumCutPasses_ /*: 0*/;
        feasible = solveWithCuts(cuts, numberPasses, node);
      }
    }
#ifdef CHECK_KNOWN_SOLUTION
    if ((specialOptions_ & 1) != 0 && onOptimalPath) {
      if (solver_->getRowCutDebuggerAlways()->optimalValue() < getCutoff()) {
        if (!solver_->getRowCutDebugger() || !feasible) {
          // dj fix did something???
          solver_->writeMpsNative("infeas2.mps", nullptr, nullptr, 2);
          solver_->getRowCutDebuggerAlways()->printOptimalSolution(*solver_);
#ifndef NDEBUG
          const OsiRowCutDebugger *debugger = solver_->getRowCutDebugger();
#endif
          assert(debugger);
          int numberRows0 = continuousSolver_->getNumRows();
          int numberRows = solver_->getNumRows();
          const CoinPackedMatrix *rowCopy = solver_->getMatrixByRow();
          const int *rowLength = rowCopy->getVectorLengths();
          const double *elements = rowCopy->getElements();
          const int *column = rowCopy->getIndices();
          const CoinBigIndex *rowStart = rowCopy->getVectorStarts();
          const double *rowLower = solver_->getRowLower();
          const double *rowUpper = solver_->getRowUpper();
          for (int iRow = numberRows0; iRow < numberRows; iRow++) {
            OsiRowCut rc;
            rc.setLb(rowLower[iRow]);
            rc.setUb(rowUpper[iRow]);
            CoinBigIndex start = rowStart[iRow];
            rc.setRow(rowLength[iRow], column + start, elements + start, false);
            CoinAssert(!debugger->invalidCut(rc));
          }
          assert(feasible);
        }
      }
    }
#endif
    if (statistics_) {
      assert(numberNodes2_);
      assert(statistics_[numberNodes2_ - 1]);
      assert(statistics_[numberNodes2_ - 1]->node() == numberNodes2_ - 1);
      statistics_[numberNodes2_ - 1]->endOfBranch(
        numberIterations_ - saveNumber,
        feasible ? solver_->getObjValue() : COIN_DBL_MAX);
    }
    /*
          Are we still feasible? If so, create a node and do the work to attach
       a branching object, reoptimising as needed if chooseBranch() identifies
          monotone objects.

          Finally, attach a partial nodeInfo object and store away any cuts that
       we created back in solveWithCuts. addCuts() will initialise the reference
          counts for these new cuts.

          This next test can be problematic if we've discovered an
          alternate equivalent answer and subsequently fathom the solution
          known to the row cut debugger due to bounds.
        */
#ifdef CHECK_KNOWN_SOLUTION
    if (onOptimalPath) {
      bool objLim = solver_->isDualObjectiveLimitReached();
      if (!feasible && !objLim) {
        if (solver_->getRowCutDebuggerAlways()->optimalValue() < getCutoff()) {
          printf("infeas2\n");
          solver_->getRowCutDebuggerAlways()->printOptimalSolution(*solver_);
          solver_->writeMpsNative("infeas.mps", nullptr, nullptr, 2);
          CoinWarmStartBasis *slack = dynamic_cast< CoinWarmStartBasis * >(solver_->getEmptyWarmStart());
          solver_->setWarmStart(slack);
          delete slack;
          solver_->setHintParam(OsiDoReducePrint, false, OsiHintDo, 0);
          solver_->initialSolve();
          assert(!solver_->isProvenOptimal());
          assert(feasible || objLim);
        }
      }
    }
#endif
    bool checkingNode = false;
    if (feasible) {
#ifdef FUNNY_BRANCHING2
      // Far too clever
      if ((numberThreads_ == -10 || true) && node->numberBranches() == 2) {
        // see if any parent branches redundant
        // Look at state of "node"
        CbcNodeInfo *nodeInfo = node->nodeInfo();
        if (nodeInfo) {
          // See if any branched variables off bounds
          const double *dj = solver_->getReducedCost();
          const double *lower = solver_->getColLower();
          const double *upper = solver_->getColUpper();
          const double *solution = solver_->getColSolution();
          int numberColumns = solver_->getNumCols();
          double *currentLower = CoinCopyOfArray(lower, numberColumns);
          double *currentUpper = CoinCopyOfArray(upper, numberColumns);
          char *touched = new char[numberColumns];
          memset(touched, 0, numberColumns);
          double direction = solver_->getObjSenseInCbc();
          bool canDelete = nodeInfo->numberBranchesLeft() > 0;
          // int numberBounds = nodeInfo->numberChangedBounds();
          // const int * which = nodeInfo->variables();
          // const double * bounds = nodeInfo->newBounds();
          const OsiBranchingObject *obj = node->branchingObject();
          const CbcIntegerBranchingObject *objectI = dynamic_cast< const CbcIntegerBranchingObject * >(obj);
          if (objectI) {
            const CbcSimpleInteger *object1 = dynamic_cast< const CbcSimpleInteger * >(objectI->object());
            int iColumn1 = -1;
            int way1 = 0;
            const double *bounds1 = nullptr;
            bool zeroOne1 = false;
            if (object1) {
              iColumn1 = object1->columnNumber();
              double originalLower1 = object1->originalLowerBound();
              double originalUpper1 = object1->originalUpperBound();
              // Unset all bounds from parents
              CbcPartialNodeInfo *partial = dynamic_cast< CbcPartialNodeInfo * >(nodeInfo);
              touched[iColumn1] = 1;
              if (partial) {
                /* maybe don't do if obj hasn't changed
                                as then you might get loop
                                at present just 0-1
                                as need to know original bound
                                */
                int n = partial->numberChangedBounds();
                const int *which = partial->variables();
                const double *values = partial->newBounds();
                for (int i = 0; i < n; i++) {
                  int variable = which[i];
                  int k = variable & 0x3fffffff;
                  assert(k != iColumn1);
                  if (!touched[k]) {
                    if ((variable & 0x80000000) == 0) {
                      // lower bound changing
                      assert(currentLower[k] == 1.0);
                      currentLower[k] = 0.0;
                    } else {
                      // upper bound changing
                      assert(currentUpper[k] == 0.0);
                      currentUpper[k] = 1.0;
                    }
                  }
                }
              }
              zeroOne1 = originalLower1 == 0.0 && originalUpper1 == 1.0;
              way1 = objectI->way();
              assert(way1 == -1 || way1 == 1);
              int kWay = way1;
              // way1 = -way1; // what last branch did
              // work out using bounds
              if (objectI->downBounds()[1] >= upper[iColumn1] && objectI->downBounds()[0] <= lower[iColumn1])
                way1 = -1;
              else
                way1 = 1;
              assert(kWay == -way1);
              if (way1 < 0) {
                // must have been down branch
                bounds1 = objectI->downBounds();
              } else {
                // must have been up branch
                bounds1 = objectI->upBounds();
              }
              // double check bounds
              assert(bounds1[0] <= lower[iColumn1] && bounds1[1] >= upper[iColumn1]);
            }
            bool inBetween = false;
#ifdef CBC_PRINT2
            printf("%d (way %d) with down bounds %g, %g and up bounds %g, %g "
                   "current bounds %g, %g solution %g dj %g (bleft %d)\n",
              iColumn1, way1, objectI->downBounds()[0],
              objectI->downBounds()[1], objectI->upBounds()[0],
              objectI->upBounds()[1], lower[iColumn1], upper[iColumn1],
              solution[iColumn1], dj[iColumn1],
              nodeInfo->numberBranchesLeft());
#endif
            while (nodeInfo->parent()) {
              nodeInfo = nodeInfo->parent();
              CbcNode *nodeLook = nodeInfo->mutableOwner();
              if (!nodeLook || nodeLook->objectiveValue() == 0.5 * COIN_DBL_MAX)
                continue;
              OsiBranchingObject *obj = nodeLook->modifiableBranchingObject();
              CbcIntegerBranchingObject *objectI = dynamic_cast< CbcIntegerBranchingObject * >(obj);
              // const OsiObject * object2a = obj->originalObject();
              // assert (object2a);
              const CbcSimpleInteger *object2 = dynamic_cast< const CbcSimpleInteger * >(objectI->object());
              if (nodeInfo->numberBranchesLeft() && object2) {
                int iColumn2 = object2->columnNumber();
                double originalLower = object2->originalLowerBound();
                double originalUpper = object2->originalUpperBound();
                bool zeroOne2 = originalLower == 0.0 && originalUpper == 1.0;
                zeroOne1 = true; // temp
                double newUpper = originalUpper;
                double newLower = originalLower;
                // double value = solution[iColumn2];
                double djValue = dj[iColumn2] * direction;
                int way = objectI->way();
                assert(way == -1 || way == 1);
                way = -way; // what last branch did
#ifdef CBC_PRINT2
                printf(
                  "%d (way %d) with down bounds %g, %g and up bounds %g, %g "
                  "current bounds %g, %g solution %g dj %g (bleft %d)\n",
                  iColumn2, way, objectI->downBounds()[0],
                  objectI->downBounds()[1], objectI->upBounds()[0],
                  objectI->upBounds()[1], lower[iColumn2], upper[iColumn2],
                  solution[iColumn2], djValue,
                  nodeInfo->numberBranchesLeft());
#endif
                /*if (objectI->downBounds()[0]==0&&objectI->downBounds()[1]==1&&
                                    objectI->upBounds()[0]==0&&objectI->upBounds()[1]==1)
                                    assert(lower[iColumn2]<upper[iColumn2]);*/
                if (way < 0) {
                  // must have been down branch
                  const double *bounds = objectI->downBounds();
                  if (djValue > 1.0e-3 || solution[iColumn2] < upper[iColumn2] - 1.0e-5) {
                    if (canDelete) {
                      // nRedundantDown++;
#ifndef JJF_ONE
                      COIN_DETAIL_PRINT(
                        printf("%d redundant branch down with bounds %g, %g "
                               "current upper %g solution %g dj %g\n",
                          iColumn2, bounds[0], bounds[1],
                          upper[iColumn2], solution[iColumn2], djValue));
#endif
                      if (bounds[0] == bounds[1] || zeroOne2 || (bounds[0] == lower[iColumn2] && false)) {
                        {
                          // get rid of node as far as branching
                          nodeLook->setObjectiveValue(0.5 * COIN_DBL_MAX);
                          objectI->deactivate();
                        }
                        previousBounds(node, nodeInfo, iColumn2, newLower,
                          newUpper, 2);
                        solver_->setColUpper(iColumn2, newUpper);
                        assert(newLower == lower[iColumn2]);
                      } else {
                        COIN_DETAIL_PRINT(printf("SKipping\n"));
                      }
                    } else if (iColumn1 >= 0 && iColumn1 != iColumn2 && (!inBetween || true) && zeroOne1 && zeroOne2 && false) {
#ifndef JJF_ONE
                      if (true) {
                        // add in bounds
                        newLower = bounds1[0];
                        newUpper = bounds1[1];
                        COIN_DETAIL_PRINT(
                          printf("setting bounds of %g and %g (column %d) on "
                                 "other branch for column %d\n",
                            newLower, newUpper, iColumn1, iColumn2));
                        int infeasible = objectI->applyExtraBounds(
                          iColumn1, newLower, newUpper, objectI->way());
                        if (infeasible) {
                          COIN_DETAIL_PRINT(printf("infeasa!\n"));
                          // get rid of node as far as branching
                          nodeLook->setObjectiveValue(0.5 * COIN_DBL_MAX);
                        }
                      }
#endif
                    }
                    // break;
                  } else {
                    inBetween = true;
                  }
                } else {
                  // must have been up branch
                  const double *bounds = objectI->upBounds();
                  if (djValue < -1.0e-3 || solution[iColumn2] > lower[iColumn2] + 1.0e-5) {
                    if (canDelete) {
                      // nRedundantUp++;
#ifndef JJF_ONE
                      COIN_DETAIL_PRINT(
                        printf("%d redundant branch up with bounds %g, %g "
                               "current lower %g solution %g dj %g\n",
                          iColumn2, bounds[0], bounds[1],
                          lower[iColumn2], solution[iColumn2], djValue));
#endif
                      if (bounds[0] == bounds[1] || zeroOne2 || (bounds[1] == upper[iColumn2] && false)) {
                        {
                          // get rid of node as far as branching
                          nodeLook->setObjectiveValue(0.5 * COIN_DBL_MAX);
                          objectI->deactivate();
                        }
                        previousBounds(node, nodeInfo, iColumn2, newLower,
                          newUpper, 1);
                        solver_->setColLower(iColumn2, newLower);
                        assert(newUpper == upper[iColumn2]);
                      } else {
                        COIN_DETAIL_PRINT(printf("SKipping\n"));
                      }
                    } else if (iColumn1 >= 0 && iColumn1 != iColumn2 && (!inBetween || true) && zeroOne1 && zeroOne2 && false) {
#ifndef JJF_ONE
                      // add in bounds
                      newLower = bounds1[0];
                      newUpper = bounds1[1];
                      COIN_DETAIL_PRINT(
                        printf("setting bounds of %g and %g (column %d) on "
                               "other branch for column %d\n",
                          newLower, newUpper, iColumn1, iColumn2));
                      int infeasible = objectI->applyExtraBounds(
                        iColumn1, newLower, newUpper, objectI->way());
                      if (infeasible) {
                        COIN_DETAIL_PRINT(printf("infeasb!\n"));
                        // get rid of node as far as branching
                        nodeLook->setObjectiveValue(0.5 * COIN_DBL_MAX);
                      }
#endif
                    }
                    // break;
                  } else {
                    inBetween = true;
                  }
                }
              } else {
                // odd
                break;
              }
            }
          }
          delete[] currentLower;
          delete[] currentUpper;
        }
      }
#endif
      if (parallelMode() >= 0)
        newNode = new CbcNode();
      // Set objective value (not so obvious if NLP etc)
      setObjectiveValue(newNode, node);
      int anyAction = -1;
      bool resolved = false;
      if (newNode->objectiveValue() >= getCutoff()) {
        anyAction = -2;
      } else { // only allow at most a few passes
        int numberPassesLeft = 5;
        checkingNode = true;
        OsiSolverBranch *branches = nullptr;
        // point to useful information
        anyAction = chooseBranch(newNode, numberPassesLeft, node, cuts, resolved,
          lastws, lowerBefore, upperBefore, branches);
      }
      /*
            If we end up infeasible, we can delete the new node immediately.
         Since this node won't be needing the cuts we collected, decrement the
         reference counts. If we are feasible, then we'll be placing this node
         into the live set, so increment the reference count in the current
         (parent) nodeInfo.
            */
      lockThread();
      if (anyAction == -2) {
        if (parallelMode() > 0) {
          assert(masterThread_);
          assert(node->nodeInfo());
          node->nodeInfo()->decrement();
          delete newNode;
          assert(node->nodeInfo());
          node->nodeInfo()->increment();
          newNode = nullptr;
        } else if (parallelMode() == 0) {
          delete newNode;
          newNode = nullptr;
        } else {
          // assert (newNode->active());
          newNode->setActive(false);
        }
        // say strong doing well
        if (checkingNode)
          setSpecialOptions(specialOptions_ | 8);
        for (i = 0; i < currentNumberCuts_; i++) {
          if (addedCuts_[i]) {
            if (!addedCuts_[i]->decrement(1)) {
              delete addedCuts_[i];
            }
            addedCuts_[i] = nullptr;
            //}
          }
        }
      } else {
        assert(node->nodeInfo());
        if (parallelMode() >= 0)
          node->nodeInfo()->increment();
        if ((numberNodes_ % 20) == 0) {
          // say strong not doing as well
          setSpecialOptions(specialOptions_ & ~8);
        }
      }
      unlockThread();
    }
    /*
          At this point, there are three possibilities:
          * newNode is live and will require further branching to resolve
          (variable() >= 0). Increment the cut reference counts by
          numberBranches() to allow for use by children of this node, and
          decrement by 1 because we've executed one arm of the branch of our
          parent (consuming one reference). Before we push newNode onto the
          search tree, try for a heuristic solution.
          * We have a solution, in which case newNode is non-null but we have no
          branching variable. Decrement the cut counts and save the solution.
          * The node was found to be infeasible, in which case it's already been
          deleted, and newNode is null.
        */
    // Set currentNode_ so can be used in handler
    currentNode_ = newNode;
    if (eventHandler_ && !eventHandler_->event(CbcEventHandler::node)) {
      eventHappened_ = true; // exit
    }
    if (parallelMode() >= 0)
      assert(!newNode || newNode->objectiveValue() <= getCutoff());
    else
      assert(!newNode->active() || newNode->objectiveValue() <= getCutoff());
    if (statistics_) {
      assert(numberNodes2_);
      assert(statistics_[numberNodes2_ - 1]);
      assert(statistics_[numberNodes2_ - 1]->node() == numberNodes2_ - 1);
      if (newNode && newNode->active())
        statistics_[numberNodes2_ - 1]->updateInfeasibility(
          newNode->numberUnsatisfied());
      else
        statistics_[numberNodes2_ - 1]->sayInfeasible();
    }
    lockThread();
    bool locked = true;
    if (parallelMode() <= 0) {
      if (numberUpdateItems_) {
        for (i = 0; i < numberUpdateItems_; i++) {
          CbcObjectUpdateData *update = updateItems_ + i;
          CbcObject *object = dynamic_cast< CbcObject * >(update->object_);
#ifndef NDEBUG
          bool found = false;
          for (int j = 0; j < numberObjects_; j++) {
            if (update->object_ == object_[j]) {
              found = true;
              break;
            }
          }
          assert(found);
#endif
          if (object)
            object->updateInformation(*update);
        }
        numberUpdateItems_ = 0;
      }
    }
    if (newNode)
      if (newNode && newNode->active()) {
        if (newNode->branchingObject() == nullptr) {
          const double *solution = solver_->getColSolution();
          CbcEventHandler::CbcAction action = dealWithEventHandler(
            CbcEventHandler::beforeSolution1, getSolverObjValue(), solution);
          if (action == CbcEventHandler::addCuts || solverCharacteristics_->solverType() == 4) {
            // need to check if any cuts would do anything
            OsiCuts theseCuts;
            // reset probing info
            // if (probingInfo_)
            // probingInfo_->initializeFixing(solver_);
            for (int i = 0; i < numberCutGenerators_; i++) {
              bool generate = generator_[i]->normal();
              // skip if not optimal and should be (maybe a cut generator has
              // fixed variables)
              if (generator_[i]->needsOptimalBasis() && !solver_->basisIsAvailable())
                generate = false;
              if (!generator_[i]->mustCallAgain())
                generate = false; // only special cuts
              if (generate) {
                generator_[i]->generateCuts(theseCuts, -1, solver_, nullptr);
                int numberRowCutsAfter = theseCuts.sizeRowCuts();
                if (numberRowCutsAfter)
                  break;
              }
            }
            int numberRowCutsAfter = theseCuts.sizeRowCuts();
            if (numberRowCutsAfter || action == CbcEventHandler::addCuts) {
              // need dummy branch
              newNode->setBranchingObject(new CbcDummyBranchingObject(this));
              newNode->nodeInfo()->initializeInfo(1);
              // add in cuts
              for (int i = 0; i < numberRowCutsAfter; i++) {
                theseCuts.rowCut(i).setEffectiveness(COIN_DBL_MAX);
                globalCuts_.addCutIfNotDuplicate(theseCuts.rowCut(i));
              }
            }
          }
        }
        if (newNode->branchingObject()) {
          handler_->message(CBC_BRANCH, messages_)
            << numberNodes_ << trueObjValue(newNode->objectiveValue())
            << newNode->numberUnsatisfied() << newNode->depth()
            << CoinMessageEol;
          // Increment cut counts (taking off current)
          int numberLeft = newNode->numberBranches();
          for (i = 0; i < currentNumberCuts_; i++) {
            if (addedCuts_[i]) {
#ifdef CHECK_CUT_COUNTS
              printf("Count on cut %x increased by %d\n", addedCuts_[i],
                numberLeft - 1);
#endif
              addedCuts_[i]->increment(numberLeft - 1);
            }
          }
          unlockThread();
          locked = false;
          double estValue = newNode->guessedObjectiveValue();
          int found = -1;
          double *newSolution = new double[numberColumns];
          double heurValue = getCutoff();
          int iHeur;
          int whereFrom = 3;
          // allow more heuristics
          currentPassNumber_ = 0;
          for (iHeur = 0; iHeur < numberHeuristics_; iHeur++) {
            // skip if can't run here
            if (!heuristic_[iHeur]->shouldHeurRun(whereFrom))
              continue;
            double saveValue = heurValue;
            int ifSol = heuristic_[iHeur]->solution(heurValue, newSolution);
            if (ifSol > 0) {
              // new solution found
              heuristic_[iHeur]->incrementNumberSolutionsFound();
              found = iHeur;
              if (parallelMode() > 0) {
                lockThread();
                baseModel->incrementUsed(newSolution);
                unlockThread();
              } else {
                lastHeuristic_ = heuristic_[found];
#ifdef HEURISTIC_INFORM
                printf("HEUR %s where %d D\n", lastHeuristic_->heuristicName(),
                  whereFrom);
#endif
                setBestSolution(CBC_ROUNDING, heurValue, newSolution);
                foundSolution = 1;
                whereFrom |= 8; // say solution found
              }
            } else if (ifSol < 0) { // just returning an estimate
              estValue = heurValue; // std::min(heurValue, estValue) ;
              heurValue = saveValue;
            }
          }
          if (found >= 0 && parallelMode() > 0) {
            lastHeuristic_ = heuristic_[found];
#if CBC_USEFUL_PRINTING > 1
            printf("HEUR %s where %d D\n", lastHeuristic_->heuristicName(),
              whereFrom);
#endif
            setBestSolution(CBC_ROUNDING, heurValue, newSolution);
            foundSolution = 1;
          }
          delete[] newSolution;
          newNode->setGuessedObjectiveValue(estValue);
          if (parallelMode() >= 0) {
            if (!masterThread_) // only if serial
              tree_->push(newNode);
          }
          if (statistics_) {
            if (numberNodes2_ == maximumStatistics_) {
              maximumStatistics_ = 2 * maximumStatistics_;
              CbcStatistics **temp = new CbcStatistics *[maximumStatistics_];
              memset(temp, 0, maximumStatistics_ * sizeof(CbcStatistics *));
              memcpy(temp, statistics_,
                numberNodes2_ * sizeof(CbcStatistics *));
              delete[] statistics_;
              statistics_ = temp;
            }
            assert(!statistics_[numberNodes2_]);
            statistics_[numberNodes2_] = new CbcStatistics(newNode, this);
          }
          numberNodes2_++;
#ifdef CHECK_NODE
          printf("Node %x pushed on tree c\n", newNode);
#endif
        } else {
          if (solverCharacteristics_ && // we may be in a non standard bab
            solverCharacteristics_
              ->solutionAddsCuts() // we are in some kind of OA based bab.
          ) {

            std::cerr << "You should never get here" << std::endl;
            throw CoinError("Nodes should not be fathomed on integer "
                            "infeasibility in this setting",
              "branchAndBound", "CbcModel");
          }
          for (i = 0; i < currentNumberCuts_; i++) {
            if (addedCuts_[i]) {
              if (!addedCuts_[i]->decrement(1)) {
                delete addedCuts_[i];
                addedCuts_[i] = nullptr;
              }
            }
          }
          double objectiveValue = newNode->objectiveValue();
          lastHeuristic_ = nullptr;
          // Just possible solver did not know about a solution from another
          // thread!
          if (objectiveValue < getCutoff()) {
            incrementUsed(solver_->getColSolution());
            setBestSolution(CBC_SOLUTION, objectiveValue,
              solver_->getColSolution());
            // Check if was found
            if (bestObjective_ < getCutoff())
              foundSolution = 1;
          }
          // assert(nodeInfo->numberPointingToThis() <= 2) ;
          if (parallelMode() >= 0) {
            // avoid accidental pruning, if newNode was final branch arm
            node->nodeInfo()->increment();
            delete newNode;
            newNode = nullptr;
            node->nodeInfo()->decrement();
          } else {
            newNode->setActive(false);
          }
        }
      }
    if (branchesLeft) {
      // set nodenumber correctly
      if (node->nodeInfo())
        node->nodeInfo()->setNodeNumber(numberNodes2_);
      if (parallelMode() >= 0) {
        if (!masterThread_) // only if serial
          tree_->push(node);
      }
      if (statistics_) {
        if (numberNodes2_ == maximumStatistics_) {
          maximumStatistics_ = 2 * maximumStatistics_;
          CbcStatistics **temp = new CbcStatistics *[maximumStatistics_];
          memset(temp, 0, maximumStatistics_ * sizeof(CbcStatistics *));
          memcpy(temp, statistics_, numberNodes2_ * sizeof(CbcStatistics *));
          delete[] statistics_;
          statistics_ = temp;
        }
        assert(!statistics_[numberNodes2_]);
        statistics_[numberNodes2_] = new CbcStatistics(node, this);
      }
      numberNodes2_++;
      // nodeOnTree=true; // back on tree
      // deleteNode = false ;
#ifdef CHECK_NODE
      printf("Node %x pushed back on tree - %d left, %d count\n", node,
        node->nodeInfo()->numberBranchesLeft(),
        node->nodeInfo()->numberPointingToThis());
#endif
      if (parallelMode() > 0) {
        assert(node->nodeInfo());
        node->nodeInfo()->decrement();
      }
    } else {
      /*
              This node has been completely expanded and can be removed from the
         live set.
            */
      if (parallelMode() > 0) {
        assert(masterThread_);
        assert(node->nodeInfo());
        node->nodeInfo()->decrement();
      }
      assert(node->nodeInfo());
      if (parallelMode() >= 0) {
        if (!node->nodeInfo()->numberBranchesLeft())
          node->nodeInfo()->allBranchesGone(); // can clean up
        // Clear the CbcThread node pointer while holding the lock so the
        // master thread cannot read a dangling pointer after we free the node.
        // Re-acquire if it was released earlier (e.g. for heuristic runs).
        if (masterThread_) {
          if (!locked) {
            lockThread();
            locked = true;
          }
          masterThread_->setNode(nullptr);
        }
        deleteNode(node);
        node = nullptr;
      } else {
        node->setActive(false);
      }
    }
    if (locked)
      unlockThread();
  } else {
    // add cuts found to be infeasible (on bound)!
    COIN_DETAIL_PRINT(
      printf("found to be infeas! - branches left %d - cutoff %g\n",
        node->nodeInfo()->numberBranchesLeft(), getCutoff()));
#ifdef COIN_DETAIL
    node->print();
#endif
    // abort();
    assert(node->nodeInfo());
    if (parallelMode() >= 0) {
      if (!node->nodeInfo()->numberBranchesLeft())
        node->nodeInfo()->allBranchesGone(); // can clean up
      delete node;
      node = nullptr;
    } else {
      node->setActive(false);
    }
  }
  /*
      Delete cuts to get back to the original system.

      I'm thinking this is redundant --- the call to addCuts that conditions
     entry to this code block also performs this action.
    */
#ifndef JJF_ONE
  // if (numberThreads_)
  {
    int numberToDelete = getNumRows() - numberRowsAtContinuous_;
    if (numberToDelete) {
      int *delRows = new int[numberToDelete];
      int i;
      for (i = 0; i < numberToDelete; i++)
        delRows[i] = i + numberRowsAtContinuous_;
      solver_->deleteRows(numberToDelete, delRows);
      delete[] delRows;
    }
    numberNewCuts_ = 0;
  }
#endif
  delete lastws;
  delete[] lowerBefore;
  delete[] upperBefore;
  if (bestObjective > bestObjective_)
    foundSolution = 2;
  if (parallelMode() > 0 && foundSolution) {
    lockThread();
    // might as well mark all including continuous
    int numberColumns = solver_->getNumCols();
    for (int i = 0; i < numberColumns; i++) {
      baseModel->usedInSolution_[i] += usedInSolution_[i];
      usedInSolution_[i] = 0;
    }
    if (bestObjective_ < baseModel->bestObjective_ && bestObjective_ < baseModel->getCutoff()) {
      baseModel->bestObjective_ = bestObjective_;
      int numberColumns = solver_->getNumCols();
      if (!baseModel->bestSolution_)
        baseModel->bestSolution_ = new double[numberColumns];
      CoinCopyN(bestSolution_, numberColumns, baseModel->bestSolution_);
      baseModel->setCutoff(getCutoff());
      baseModel->incumbentCount_++;
      // Report through baseModel's own handler (the one wired to the B&B
      // progress table via CbcOutputHandler/bnbOut_) rather than this
      // worker's handler, which is a CbcSilentHandler clone (see
      // CbcOutputHandler::clone()) and would otherwise swallow the message
      // entirely -- this is what made opportunistic-mode (-threads>=1)
      // incumbents show up with no "Method" attribution at all. We are
      // already inside the lockThread()/unlockThread() pair guarding
      // baseModel's shared fields above, so this is safe from the same
      // race the removed comment warned about. Report the real heuristic
      // (if any) instead of a generic "heuristic" label, mirroring the
      // serial (non-threaded) reporting in CbcModel::setBestSolution().
      if (lastHeuristic_) {
        baseModel->handler_->message(CBC_ROUNDING, messages_)
          << trueBestObjValue() << lastHeuristic_->heuristicName()
          << baseModel->numberIterations_ << baseModel->numberNodes_
          << currentDepth_ << tree_->size()
          << getCurrentSeconds() << CoinMessageEol;
      } else {
        baseModel->handler_->message(CBC_SOLUTION, messages_)
          << trueBestObjValue() << baseModel->numberIterations_ << baseModel->numberNodes_
          << currentDepth_ << tree_->size()
          << getCurrentSeconds() << CoinMessageEol;
      }
    }
    baseModel->numberSolutions_++;
    unlockThread();
  }
  numberCutGenerators_ = saveNumberCutGenerators;
  return foundSolution;
}
// Adds an update information object
void CbcModel::addUpdateInformation(const CbcObjectUpdateData &data)
{
  if (numberUpdateItems_ == maximumNumberUpdateItems_) {
    maximumNumberUpdateItems_ += 10;
    CbcObjectUpdateData *temp = new CbcObjectUpdateData[maximumNumberUpdateItems_];
    for (int i = 0; i < maximumNumberUpdateItems_ - 10; i++)
      temp[i] = updateItems_[i];
    delete[] updateItems_;
    updateItems_ = temp;
  }
  updateItems_[numberUpdateItems_++] = data;
}
// Returns bounds just before where - initially original bounds - also sets
// bounds
void CbcModel::previousBounds(CbcNode *node, CbcNodeInfo *where, int iColumn,
  double &lower, double &upper, int force)
{
  int i;
  int nNode = 0;
  CbcNodeInfo *nodeInfo = node->nodeInfo();
  int nWhere = -1;

  /*
      Accumulate the path from node to the root in walkback_
    */
  while (nodeInfo) {
    // printf("nNode = %d, nodeInfo = %x\n",nNode,nodeInfo);
    walkback_[nNode++] = nodeInfo;
    nodeInfo = nodeInfo->parent();
    if (nNode == maximumDepth_) {
      redoWalkBack();
    }
    if (nodeInfo == where)
      nWhere = nNode;
  }
  assert(nWhere >= 0);
  nWhere = nNode - nWhere;
  for (i = 0; i < nWhere; i++) {
    --nNode;
    walkback_[nNode]->applyBounds(iColumn, lower, upper, 0);
  }
  // correct bounds
  walkback_[nNode]->applyBounds(iColumn, lower, upper, 3);
  CbcNode *nodeLook = walkback_[nNode]->mutableOwner();
  if (nodeLook) {
    OsiBranchingObject *obj = nodeLook->modifiableBranchingObject();
    CbcIntegerBranchingObject *objectI = dynamic_cast< CbcIntegerBranchingObject * >(obj);
    // const OsiObject * object2 = obj->orig
#ifndef NDEBUG
    const CbcSimpleInteger *object2 = dynamic_cast< const CbcSimpleInteger * >(objectI->object());
    assert(object2);
    assert(iColumn == object2->columnNumber());
#endif
    double bounds[2];
    bounds[0] = lower;
    bounds[1] = upper;
    objectI->setDownBounds(bounds);
    objectI->setUpBounds(bounds);
  }
  while (nNode) {
    --nNode;
    walkback_[nNode]->applyBounds(iColumn, lower, upper, force);
  }
}
/* Return pseudo costs
   If not all integers or not pseudo costs - returns all zero
   Length of arrays are numberIntegers() and entries
      correspond to integerVariable()[i]
      User must allocate arrays before call
*/
void CbcModel::fillPseudoCosts(double *downCosts, double *upCosts,
  int *priority, int *numberDown, int *numberUp,
  int *numberDownInfeasible,
  int *numberUpInfeasible) const
{
  CoinFillN(downCosts, numberIntegers_, 1.0);
  CoinFillN(upCosts, numberIntegers_, 1.0);
  if (priority) {
    CoinFillN(priority, numberIntegers_, 1000000);
  }
  if (numberDown) {
    CoinFillN(numberDown, numberIntegers_, 1);
    CoinFillN(numberUp, numberIntegers_, 1);
  }
  if (numberDownInfeasible) {
    CoinZeroN(numberDownInfeasible, numberIntegers_);
    CoinZeroN(numberUpInfeasible, numberIntegers_);
  }
  int numberColumns = getNumCols();
  int *back = new int[numberColumns];
  int i;
  for (i = 0; i < numberColumns; i++)
    back[i] = -1;
  for (i = 0; i < numberIntegers_; i++)
    back[integerVariable_[i]] = i;
#if CBC_USEFUL_PRINTING > 1
  int numberNot = 0;
#endif
  for (i = 0; i < numberObjects_; i++) {
    CbcSimpleIntegerDynamicPseudoCost *obj = dynamic_cast< CbcSimpleIntegerDynamicPseudoCost * >(object_[i]);
    if (!obj)
      continue;
#if CBC_USEFUL_PRINTING > 1
    if (obj->numberTimesDown() < numberBeforeTrust_ || obj->numberTimesUp() < numberBeforeTrust_)
      numberNot++;
#endif
    int iColumn = obj->columnNumber();
    iColumn = back[iColumn];
    assert(iColumn >= 0);
    if (priority)
      priority[iColumn] = obj->priority();
    if (numberDown) {
      numberDown[iColumn] = obj->numberTimesDown();
      numberUp[iColumn] = obj->numberTimesUp();
#if DETERMINISTIC_TUNING > 0
      // better ?
      if (numberDown[iColumn])
        downCosts[iColumn] = obj->sumDownCost() / numberDown[iColumn];
      else
        downCosts[iColumn] = obj->downDynamicPseudoCost();
      if (numberUp[iColumn])
        upCosts[iColumn] = obj->sumUpCost() / numberUp[iColumn];
      else
        upCosts[iColumn] = obj->upDynamicPseudoCost();
#else
      downCosts[iColumn] = obj->downDynamicPseudoCost();
      upCosts[iColumn] = obj->upDynamicPseudoCost();
#endif
    } else {
      downCosts[iColumn] = obj->downDynamicPseudoCost();
      upCosts[iColumn] = obj->upDynamicPseudoCost();
    }
    if (numberDownInfeasible) {
      numberDownInfeasible[iColumn] = obj->numberTimesDownInfeasible();
      numberUpInfeasible[iColumn] = obj->numberTimesUpInfeasible();
    }
  }
#if CBC_USEFUL_PRINTING > 5
  if (priority)
    printf("Before fathom %d not trusted out of %d\n", numberNot,
      numberIntegers_);
#endif
  delete[] back;
}
// Redo walkback arrays
void CbcModel::redoWalkBack()
{
  int nNode = maximumDepth_;
  maximumDepth_ *= 2;
  CbcNodeInfo **temp = new CbcNodeInfo *[maximumDepth_];
  CbcNodeInfo **temp2 = new CbcNodeInfo *[maximumDepth_];
  memset(temp2, 0, maximumDepth_ * sizeof(CbcNodeInfo *));
  int *temp3 = new int[maximumDepth_];
  memset(temp3, 0, maximumDepth_ * sizeof(int));
  for (int i = 0; i < nNode; i++) {
    temp[i] = walkback_[i];
    temp2[i] = lastNodeInfo_[i];
    temp3[i] = lastNumberCuts_[i];
  }
  delete[] walkback_;
  walkback_ = temp;
  delete[] lastNodeInfo_;
  lastNodeInfo_ = temp2;
  delete[] lastNumberCuts_;
  lastNumberCuts_ = temp3;
}
/* Return true if we want to do cuts
   If allowForTopOfTree zero then just does on multiples of depth
   if 1 then allows for doing at top of tree
   if 2 then says if cuts allowed anywhere apart from root
   if 3 then gives smallest valid depth >shallow
*/
bool CbcModel::doCutsNow(int allowForTopOfTree) const
{
  int whenCutsUse = whenCuts_;
  int alwaysReturnAt10 = whenCutsUse % 100000;
  if (whenCutsUse > 0 && alwaysReturnAt10) {
    whenCutsUse -= alwaysReturnAt10;
    if (currentDepth_ > 10)
      return false;
  }
  // if (currentDepth_>10)
  // return false;
#define TRY_IDEA1 2
  int size = continuousSolver_->getNumRows() + continuousSolver_->getNumCols();

  if (true && (whenCutsUse < 0 || (size <= 500 - 500 * TRY_IDEA1 && allowForTopOfTree != 3))) {
    int whenCuts = (size <= 500) ? -1 : 1;
    // whenCuts = (size<=500) ? 1 :1;
    if (parentModel_)
      whenCuts = 1;
    // int nodeDepth = currentDepth_-1;
    bool doCuts2 = !(currentDepth_ > 11 && (currentDepth_ & 1) == whenCuts);
    if (fastNodeDepth_ > 0 && currentDepth_ > 10)
      doCuts2 = false;
    // printf("when %d node %d depth %d size %d doing cuts %s\n",whenCutsUse,
    //   numberNodes_,currentDepth_,size,doCuts2 ? "yes" : "no");
    return doCuts2;
  }
  // if (!parentModel_&&currentDepth_==7)
  // printf("q\n");
  int top = whenCutsUse / 1000000;
  int shallow = top ? (top - 1) : 9;
  int when = whenCutsUse - 1000000 * top;
#if TRY_IDEA1
  if (when < 15 && when > 1 && size <= 500)
    when /= 2;
#endif
  if ((when > 15 || (top && top < 5)) && currentDepth_ > when)
    when = 100000; // off
  bool doCuts = when ? ((currentDepth_ % when) == 0) || (when == 1) : false;
  if (allowForTopOfTree == 1 && currentDepth_ <= shallow) {
    doCuts = true;
  } else if (allowForTopOfTree == 2 && shallow >= 1) {
    doCuts = true;
#if TRY_IDEA1 < 2
  } else if (allowForTopOfTree == 3 && doCuts) {
    // only if first
    if (currentDepth_ <= shallow || currentDepth_ - when > shallow)
      doCuts = false;
#else
  } else if (allowForTopOfTree == 3) {
    // only exactly at 10
    doCuts = (currentDepth_ == 10);
#endif
  }
  // if (!doCuts&&currentDepth_&&!parentModel_)
  // printf("zzz\n");
  return doCuts;
}
// See if can stop on gap
bool CbcModel::canStopOnGap() const
{
  bool returnCode = false;
  if (bestObjective_ < 1.0e50) {
    double testGap = std::max(dblParam_[CbcAllowableGap],
      std::max(fabs(bestObjective_), fabs(bestPossibleObjective_)) * dblParam_[CbcAllowableFractionGap]);
    returnCode = (bestObjective_ - bestPossibleObjective_ < testGap && getCutoffIncrement() >= 0.0);
  }
  return returnCode;
}
// Adjust heuristics based on model
void CbcModel::adjustHeuristics()
{
  int numberRows = solver_->getNumRows();
  int numberColumns = solver_->getNumCols();
  // -1 (auto) scales with the problem; anything else is used as given.
  int nTree = diveMaxIterTree_ >= 0 ? diveMaxIterTree_ : std::max(10000, 2 * numberRows + numberColumns);
  int nRoot = diveMaxIterRoot_ >= 0 ? diveMaxIterRoot_ : std::max(40000, 8 * numberRows + 4 * numberColumns);
  // Dives set up with COIN_INT_MAX (the diveOpt > 99 active-set modes,
  // which encode options in the root limit) are left alone.
  int numberAdjusted = 0;
  for (int i = 0; i < numberHeuristics_; i++) {
    CbcHeuristicDive *heuristic = dynamic_cast< CbcHeuristicDive * >(heuristic_[i]);
    if (heuristic && heuristic->maxSimplexIterations() != COIN_INT_MAX) {
      heuristic->setMaxSimplexIterations(nTree);
      heuristic->setMaxSimplexIterationsAtRoot(nRoot);
      numberAdjusted++;
    }
  }
  if (numberAdjusted && !parentModel_ && messageHandler()->logLevel() >= 2) {
    char general[200];
    sprintf(general,
      "dive iteration limits: tree %d (%s), root %d (%s) for %d dive heuristic(s)",
      nTree, diveMaxIterTree_ >= 0 ? "diveMaxIterTree" : "auto",
      nRoot, diveMaxIterRoot_ >= 0 ? "diveMaxIterRoot" : "auto", numberAdjusted);
    messageHandler()->message(CBC_GENERAL, messages())
      << general << CoinMessageEol;
  }
}
// Number of saved solutions (including best)
int CbcModel::numberSavedSolutions() const
{
  if (!bestSolution_)
    return 0;
  else
    return numberSavedSolutions_ + 1;
}
// Set maximum number of extra saved solutions
void CbcModel::setMaximumSavedSolutions(int value)
{
  if (value < maximumSavedSolutions_) {
    for (int i = value; i < maximumSavedSolutions_; i++)
      delete[] savedSolutions_[i];
    maximumSavedSolutions_ = value;
    numberSavedSolutions_ = std::min(numberSavedSolutions_, maximumSavedSolutions_);
    if (!maximumSavedSolutions_) {
      delete[] savedSolutions_;
      savedSolutions_ = nullptr;
    }
  } else if (value > maximumSavedSolutions_) {
    double **temp = new double *[value];
    int i;
    for (i = 0; i < maximumSavedSolutions_; i++)
      temp[i] = savedSolutions_[i];
    for (; i < value; i++)
      temp[i] = nullptr;
    delete[] savedSolutions_;
    maximumSavedSolutions_ = value;
    savedSolutions_ = temp;
  }
}
// Return a saved solution objective (0==best) - COIN_DBL_MAX if off end
double CbcModel::savedSolutionObjective(int which) const
{
  if (which == 0) {
    return bestObjective_;
  } else if (which <= numberSavedSolutions_) {
    double *sol = savedSolutions_[which - 1];
    assert(static_cast< int >(sol[0]) == solver_->getNumCols());
    return sol[1];
  } else {
    return COIN_DBL_MAX;
  }
}
// Return a saved solution (0==best) - NULL if off end
const double *CbcModel::savedSolution(int which) const
{
  if (which == 0) {
    return bestSolution_;
  } else if (which <= numberSavedSolutions_) {
    double *sol = savedSolutions_[which - 1];
    assert(static_cast< int >(sol[0]) == solver_->getNumCols());
    return sol + 2;
  } else {
    return nullptr;
  }
}
// Save a solution
void CbcModel::saveExtraSolution(const double *solution,
  double objectiveValue)
{
  double *save = nullptr;
  if (maximumSavedSolutions_) {
    if (!savedSolutions_) {
      savedSolutions_ = new double *[maximumSavedSolutions_];
      for (int i = 0; i < maximumSavedSolutions_; i++)
        savedSolutions_[i] = nullptr;
    }
    int n = solver_->getNumCols();
    int k;
    for (k = numberSavedSolutions_ - 1; k >= 0; k--) {
      double *sol = savedSolutions_[k];
      assert(static_cast< int >(sol[0]) == n);
      if (objectiveValue > sol[1])
        break;
    }
    k++; // where to put
    if (k < maximumSavedSolutions_) {
      if (numberSavedSolutions_ == maximumSavedSolutions_) {
        save = savedSolutions_[numberSavedSolutions_ - 1];
      } else {
        save = new double[n + 2];
        numberSavedSolutions_++;
      }
      // move up
      for (int j = maximumSavedSolutions_ - 1; j > k; j--)
        savedSolutions_[j] = savedSolutions_[j - 1];
      savedSolutions_[k] = save;
      save[0] = n;
      save[1] = objectiveValue;
      memcpy(save + 2, solution, n * sizeof(double));
      bool allInt = (solver_->getNumIntegers() == solver_->getNumCols());
      double *x = save + 2;
      if (roundIntVars_ || allInt) {
        for (int i = 0; (i < n); ++i)
          if (solver_->isInteger(i))
            x[i] = floor(x[i] + 0.5);
      }
    }
  }
}
// Save a solution to best and move current to saved
void CbcModel::saveBestSolution(const double *solution, double objectiveValue)
{
  int n = solver_->getNumCols();
  if (bestSolution_)
    saveExtraSolution(bestSolution_, bestObjective_);
  else
    bestSolution_ = new double[n];
  bestObjective_ = objectiveValue;
#ifdef GET_ALL_SOLUTIONS
  if (dblParam_[CbcCutoffIncrement] == -3333.0) {
    double objValue = 0.0;
    const double *sol = solver_->getColSolution();
    int numberColumns = solver_->getNumCols();
    for (int i = 0; i < numberColumns; i++)
      objValue += get_All_trueobj[i] * sol[i];
    // #define PRINT_MORE_GET
#ifdef PRINT_MORE_GET
    printf("solution of %g\nXX ", objValue);
    for (int i = 0; i < numberColumns; i++) {
      if (sol[i])
        printf("(%d(%d) %g) ", i, get_All_trueseq[i], sol[i]);
    }
    printf("\n");
#endif
    // printf("SOLution of %g\n",objValue);
    if (nget_All_solutions == maxget_All_solutions) {
      int nNew = maxget_All_solutions * 2;
      int *tempI = get_All_starts;
      double *tempD = get_All_objs;
      get_All_starts = new int[nNew + 1];
      get_All_objs = new double[nNew];
      memcpy(get_All_starts, tempI, (maxget_All_solutions + 1) * sizeof(int));
      memcpy(get_All_objs, tempD, maxget_All_solutions * sizeof(double));
      delete[] tempI;
      delete[] tempD;
      tempD = get_All_rand2;
      get_All_rand2 = new double[nNew];
      memcpy(get_All_rand2, tempD, maxget_All_solutions * sizeof(double));
      delete[] tempD;
      maxget_All_solutions = nNew;
    }
    int nget_All_values = get_All_starts[nget_All_solutions];
    if (nget_All_values + solver_->getNumRows() >= maxget_All_values) {
      int nNew = maxget_All_values * 2;
      int *tempI = get_All_rows;
      double *tempD = get_All_values;
      get_All_rows = new int[nNew];
      get_All_values = new double[nNew];
      memcpy(get_All_rows, tempI, maxget_All_values * sizeof(int));
      memcpy(get_All_values, tempD, maxget_All_values * sizeof(double));
      maxget_All_values = nNew;
      delete[] tempI;
      delete[] tempD;
    }
    get_All_objs[nget_All_solutions] = objValue;
    double *rowActivity = const_cast< double * >(solver_->getRowActivity());
    int numberRows = std::min(solver_->getNumRows(), get_All_master);
    const CoinPackedMatrix *matrix = solver_->getMatrixByCol();
    matrix->times(sol, rowActivity);
    // check if duplicate
    double sum = 0.0;
    int nn = 0;
    for (int i = 0; i < numberRows; i++) {
      if (fabs(rowActivity[i]) > 1.0e-12) {
        sum += get_All_rand[i] * rowActivity[i];
        nn++;
      }
    }
    int ifDup = -1;
    for (int j = 0; j < nget_All_solutions; j++) {
      if (sum == get_All_rand2[j]) {
        int iOther = get_All_starts[j];
        if (get_All_starts[j + 1] - iOther == nn) {
          ifDup = j;
          for (int i = 0; i < numberRows; i++) {
            if (fabs(rowActivity[i]) > 1.0e-12) {
              if (i != get_All_rows[iOther] || fabs(rowActivity[i] - get_All_values[iOther]) > 1.0e12) {
                ifDup = -1;
                break;
              }
            }
          }
        }
      }
    }
    if (ifDup < 0) {
      get_All_rand2[nget_All_solutions] = sum;
      for (int i = 0; i < numberRows; i++) {
        if (fabs(rowActivity[i]) > 1.0e-12) {
          get_All_rows[nget_All_values] = i;
          get_All_values[nget_All_values++] = rowActivity[i];
        }
      }
      nget_All_solutions++;
      get_All_starts[nget_All_solutions] = nget_All_values;
    } else {
      // printf("Duplicate this cost %g other %g\n",
      //      objValue,get_All_objs[ifDup]);
      get_All_objs[ifDup] = std::min(objValue, get_All_objs[ifDup]);
    }
    bestObjective_ = 1.0e50;
  }
#endif
  memcpy(bestSolution_, solution, n * sizeof(double));
  bool allInt = (solver_->getNumIntegers() == solver_->getNumCols());
  if (roundIntVars_ || allInt) {
    for (int i = 0; (i < n); ++i)
      if (solver_->isInteger(i))
        bestSolution_[i] = floor(bestSolution_[i] + 0.5);
  }
  if ((moreSpecialOptions2_ & 65536) != 0) {
    // save a copy of solver with constraints
    delete atSolutionSolver_;
    atSolutionSolver_ = solver_->clone();
  }
  // Set unless we are already stopping
  if (status_ != 1) {
    lastNodeImprovingFeasSol_ = numberNodes_;
    lastTimeImprovingFeasSol_ = getCurrentSeconds();
  }
}
// Delete best and saved solutions
void CbcModel::deleteSolutions()
{
  delete[] bestSolution_;
  bestSolution_ = nullptr;
  if (savedSolutions_) {
    for (int i = 0; i < maximumSavedSolutions_; i++) {
      delete[] savedSolutions_[i];
      savedSolutions_[i] = nullptr;
    }
  }
  numberSavedSolutions_ = 0;
}
// Delete a saved solution and move others up
void CbcModel::deleteSavedSolution(int which)
{
  if (which > 0 && which <= numberSavedSolutions_) {
    delete[] savedSolutions_[which - 1];
    // move up
    numberSavedSolutions_--;
    for (int j = which - 1; j < numberSavedSolutions_; j++) {
      savedSolutions_[j] = savedSolutions_[j + 1];
    }
    savedSolutions_[numberSavedSolutions_] = nullptr;
  }
}

void CbcModel::goToDantzig(int numberNodes, ClpDualRowPivot *&savePivotMethod)
{
  // Possible change of pivot method
  if (!savePivotMethod && !parentModel_) {
    OsiClpSolverInterface *clpSolver = dynamic_cast< OsiClpSolverInterface * >(solver_);
    if (clpSolver && numberNodes_ >= numberNodes && numberNodes_ < 2 * numberNodes && clpSolver->getNumRows() < 10000) {
      if (numberIterations_ < (numberSolves_ + numberNodes_) * 10) {
        // if (numberIterations_<numberNodes_*20) {
        ClpSimplex *simplex = clpSolver->getModelPtr();
        ClpDualRowPivot *pivotMethod = simplex->dualRowPivot();
        ClpDualRowDantzig *pivot = dynamic_cast< ClpDualRowDantzig * >(pivotMethod);
        if (!pivot) {
          if ((simplex->moreSpecialOptions() & 2048) != 0)
            return;
          savePivotMethod = pivotMethod->clone(true);
          ClpDualRowDantzig dantzig;
          simplex->setDualRowPivotAlgorithm(dantzig);
#ifdef COIN_DEVELOP
          printf("%d node, %d iterations ->Dantzig\n", numberNodes_,
            numberIterations_);
#endif
#ifdef CBC_THREAD
          if (master_)
            master_->setDantzigState();
#endif
        }
      }
    }
  }
}

// Below this is deprecated or at least fairly deprecated
/*
   Do Integer Presolve. Returns new model.
   I have to work out cleanest way of getting solution to
   original problem at end.  So this is very preliminary.
*/
CbcModel *CbcModel::integerPresolve(bool weak)
{
  status_ = 0;
  // solve LP
  // solver_->writeMps("bad");
  bool feasible = (resolve(nullptr, 3) != 0);

  CbcModel *newModel = nullptr;
  if (feasible) {

    // get a new model
    newModel = new CbcModel(*this);
    newModel->messageHandler()->setLogLevel(messageHandler()->logLevel());

    feasible = newModel->integerPresolveThisModel(solver_, weak);
  }
  if (!feasible) {
    handler_->message(CBC_INFEAS, messages_) << CoinMessageEol;
    status_ = 0;
    secondaryStatus_ = 1;
    delete newModel;
    return nullptr;
  } else {
    newModel
      ->synchronizeModel(); // make sure everything that needs solver has it
    return newModel;
  }
}
/*
   Do Integer Presolve - destroying current model
*/
bool CbcModel::integerPresolveThisModel(OsiSolverInterface *originalSolver,
  bool weak)
{
  printf("DEPRECATED\n");
  status_ = 0;
  // solve LP
  bool feasible = (resolve(nullptr, 3) != 0);

  bestObjective_ = 1.0e50;
  numberSolutions_ = 0;
  incumbentCount_ = 0;
  numberHeuristicSolutions_ = 0;
  double cutoff = getCutoff();
  double direction = solver_->getObjSenseInCbc();
  if (cutoff < 1.0e20 && direction < 0.0)
    messageHandler()->message(CBC_CUTOFF_WARNING1, messages())
      << cutoff << -cutoff << CoinMessageEol;
  if (cutoff > bestObjective_)
    cutoff = bestObjective_;
  setCutoff(cutoff);
  int iColumn;
  int numberColumns = getNumCols();
  int originalNumberColumns = numberColumns;
  currentPassNumber_ = 0;
  synchronizeModel(); // make sure everything that needs solver has it
  if (!solverCharacteristics_) {
    OsiBabSolver *solverCharacteristics = dynamic_cast< OsiBabSolver * >(solver_->getAuxiliaryInfo());
    if (solverCharacteristics) {
      solverCharacteristics_ = solverCharacteristics;
    } else {
      // replace in solver
      OsiBabSolver defaultC;
      solver_->setAuxiliaryInfo(&defaultC);
      solverCharacteristics_ = dynamic_cast< OsiBabSolver * >(solver_->getAuxiliaryInfo());
    }
  }
  solverCharacteristics_->setSolver(solver_);
  // just point to solver_
  delete continuousSolver_;
  continuousSolver_ = solver_;
  // get a copy of original so we can fix bounds
  OsiSolverInterface *cleanModel = originalSolver->clone();
#ifdef CBC_DEBUG
  std::string problemName;
  cleanModel->getStrParam(OsiProbName, problemName);
  printf("Problem name - %s\n", problemName.c_str());
  cleanModel->activateRowCutDebugger(problemName.c_str());
  const OsiRowCutDebugger *debugger = cleanModel->getRowCutDebugger();
#endif

  // array which points from original columns to presolved
  int *original = new int[numberColumns];
  // arrays giving bounds - only ones found by probing
  // rest will be found by presolve
  double *originalLower = new double[numberColumns];
  double *originalUpper = new double[numberColumns];
  {
    const double *lower = getColLower();
    const double *upper = getColUpper();
    for (iColumn = 0; iColumn < numberColumns; iColumn++) {
      original[iColumn] = iColumn;
      originalLower[iColumn] = lower[iColumn];
      originalUpper[iColumn] = upper[iColumn];
    }
  }
  findIntegers(true);
  // save original integers
  int *originalIntegers = new int[numberIntegers_];
  int originalNumberIntegers = numberIntegers_;
  memcpy(originalIntegers, integerVariable_, numberIntegers_ * sizeof(int));

  int todo = 20;
  if (weak)
    todo = 1;
  while (currentPassNumber_ < todo) {

    currentPassNumber_++;
    numberSolutions_ = 0;
    incumbentCount_ = 0;
    // this will be set false to break out of loop with presolved problem
    bool doIntegerPresolve = (currentPassNumber_ != 20);

    // Current number of free integer variables
    // Get increment in solutions
    {
      const double *objective = cleanModel->getObjCoefficients();
      const double *lower = cleanModel->getColLower();
      const double *upper = cleanModel->getColUpper();
      double maximumCost = 0.0;
      bool possibleMultiple = true;
      int numberChanged = 0;
      for (iColumn = 0; iColumn < originalNumberColumns; iColumn++) {
        if (originalUpper[iColumn] > originalLower[iColumn]) {
          if (cleanModel->isInteger(iColumn)) {
            maximumCost = std::max(maximumCost, fabs(objective[iColumn]));
          } else if (objective[iColumn]) {
            possibleMultiple = false;
          }
        }
        if (originalUpper[iColumn] < upper[iColumn]) {
#ifdef CBC_DEBUG
          printf("Changing upper bound on %d from %g to %g\n", iColumn,
            upper[iColumn], originalUpper[iColumn]);
#endif
          cleanModel->setColUpper(iColumn, originalUpper[iColumn]);
          numberChanged++;
        }
        if (originalLower[iColumn] > lower[iColumn]) {
#ifdef CBC_DEBUG
          printf("Changing lower bound on %d from %g to %g\n", iColumn,
            lower[iColumn], originalLower[iColumn]);
#endif
          cleanModel->setColLower(iColumn, originalLower[iColumn]);
          numberChanged++;
        }
      }
      // if first pass - always try
      if (currentPassNumber_ == 1)
        numberChanged += 1;
      if (possibleMultiple && maximumCost) {
        int increment = 0;
        double multiplier = 2520.0;
        while (10.0 * multiplier * maximumCost < 1.0e8)
          multiplier *= 10.0;
        for (int j = 0; j < originalNumberIntegers; j++) {
          iColumn = originalIntegers[j];
          if (originalUpper[iColumn] > originalLower[iColumn]) {
            if (objective[iColumn]) {
              double value = fabs(objective[iColumn]) * multiplier;
              int nearest = static_cast< int >(floor(value + 0.5));
              if (fabs(value - floor(value + 0.5)) > 1.0e-8 || value > 2.1e9) {
                increment = 0;
                break; // no good
              } else if (!increment) {
                // first
                increment = nearest;
              } else {
                increment = gcd(increment, nearest);
              }
            }
          }
        }
        if (increment) {
          double value = increment;
          value /= multiplier;
          if (value * 0.999 > dblParam_[CbcCutoffIncrement]) {
            messageHandler()->message(CBC_INTEGERINCREMENT, messages())
              << value << CoinMessageEol;
            dblParam_[CbcCutoffIncrement] = value * 0.999;
          }
        }
      }
      if (!numberChanged) {
        doIntegerPresolve = false; // not doing any better
      }
    }
#ifdef CBC_DEBUG
    if (debugger)
      assert(debugger->onOptimalPath(*cleanModel));
#endif
    // do presolve - for now just clp but easy to get osi interface
    OsiClpSolverInterface *clpSolver = dynamic_cast< OsiClpSolverInterface * >(cleanModel);
    if (clpSolver) {
      ClpSimplex *clp = clpSolver->getModelPtr();
      clp->messageHandler()->setLogLevel(
        cleanModel->messageHandler()->logLevel());
      ClpPresolve pinfo;
      // printf("integerPresolve - temp switch off doubletons\n");
      // pinfo.setPresolveActions(4);
      ClpSimplex *model2 = pinfo.presolvedModel(*clp, 1.0e-8);
      if (!model2) {
        // presolve found to be infeasible
        feasible = false;
      } else {
        // update original array
        const int *originalColumns = pinfo.originalColumns();
        // just slot in new solver
        OsiClpSolverInterface *temp = new OsiClpSolverInterface(model2, true);
        numberColumns = temp->getNumCols();
        for (iColumn = 0; iColumn < originalNumberColumns; iColumn++)
          original[iColumn] = -1;
        for (iColumn = 0; iColumn < numberColumns; iColumn++)
          original[originalColumns[iColumn]] = iColumn;
        // copy parameters
        temp->copyParameters(*solver_);
        // and specialized ones
        temp->setSpecialOptions(clpSolver->specialOptions());
        delete solver_;
        solver_ = temp;
        setCutoff(cutoff);
        deleteObjects();
        if (!numberObjects_) {
          // Nothing left
          doIntegerPresolve = false;
          weak = true;
          break;
        }
        synchronizeModel(); // make sure everything that needs solver has it
        // just point to solver_
        continuousSolver_ = solver_;
        feasible = (resolve(nullptr, 3) != 0);
        if (!feasible || !doIntegerPresolve || weak)
          break;
        // see if we can get solution by heuristics
        int found = -1;
        int iHeuristic;
        double *newSolution = new double[numberColumns];
        double heuristicValue = getCutoff();
        int whereFrom = 0;
        for (iHeuristic = 0; iHeuristic < numberHeuristics_; iHeuristic++) {
          // skip if can't run here
          if (!heuristic_[iHeuristic]->shouldHeurRun(whereFrom))
            continue;
          double saveValue = heuristicValue;
          int ifSol = heuristic_[iHeuristic]->solution(heuristicValue, newSolution);
          if (ifSol > 0) {
            // better solution found
            heuristic_[iHeuristic]->incrementNumberSolutionsFound();
            found = iHeuristic;
            incrementUsed(newSolution);
            whereFrom |= 8; // say solution found
          } else if (ifSol < 0) {
            heuristicValue = saveValue;
          }
        }
        if (found >= 0) {
          // We probably already have a current solution, but just in case ...
          int numberColumns = getNumCols();
          if (!currentSolution_)
            currentSolution_ = new double[numberColumns];
          testSolution_ = currentSolution_;
          // better solution save
          lastHeuristic_ = heuristic_[found];
#ifdef HEURISTIC_INFORM
          printf("HEUR %s where %d oddE\n", lastHeuristic_->heuristicName(),
            whereFrom);
#endif
          setBestSolution(CBC_ROUNDING, heuristicValue, newSolution);
          // update cutoff
          cutoff = getCutoff();
        }
        delete[] newSolution;
        // Space for type of cuts
        maximumWhich_ = INITIAL_MAXIMUM_WHICH;
        delete[] whichGenerator_;
        whichGenerator_ = new int[maximumWhich_];
        // save number of rows
        numberRowsAtContinuous_ = getNumRows();
        maximumNumberCuts_ = 0;
        currentNumberCuts_ = 0;
        delete[] addedCuts_;
        addedCuts_ = nullptr;

        // maximum depth for tree walkback
        maximumDepth_ = 10;
        delete[] walkback_;
        walkback_ = new CbcNodeInfo *[maximumDepth_];
        lastDepth_ = 0;
        delete[] lastNodeInfo_;
        lastNodeInfo_ = new CbcNodeInfo *[maximumDepth_];
        memset(lastNodeInfo_, 0, maximumDepth_ * sizeof(CbcNodeInfo *));
        delete[] lastNumberCuts_;
        lastNumberCuts_ = new int[maximumDepth_];
        memset(lastNumberCuts_, 0, maximumDepth_ * sizeof(int));
        maximumCuts_ = 100;
        delete[] lastCut_;
        lastCut_ = new const OsiRowCut *[maximumCuts_];

        OsiCuts cuts;
        numberOldActiveCuts_ = 0;
        numberNewCuts_ = 0;
        feasible = solveWithCuts(cuts, maximumCutPassesAtRoot_, nullptr);
        currentNumberCuts_ = numberNewCuts_;
        delete[] whichGenerator_;
        whichGenerator_ = nullptr;
        delete[] walkback_;
        walkback_ = nullptr;
        delete[] addedCuts_;
        addedCuts_ = nullptr;
        if (feasible) {
          // fix anything in original which integer presolve fixed
          // for now just integers
          const double *lower = solver_->getColLower();
          const double *upper = solver_->getColUpper();
          int i;
          for (i = 0; i < originalNumberIntegers; i++) {
            iColumn = originalIntegers[i];
            int jColumn = original[iColumn];
            if (jColumn >= 0) {
              if (upper[jColumn] < originalUpper[iColumn])
                originalUpper[iColumn] = upper[jColumn];
              if (lower[jColumn] > originalLower[iColumn])
                originalLower[iColumn] = lower[jColumn];
            }
          }
        }
      }
    }
    if (!feasible || !doIntegerPresolve) {
      break;
    }
  }
  // solver_->writeMps("xx");
  delete cleanModel;
  delete[] originalIntegers;
  numberColumns = getNumCols();
  delete[] originalColumns_;
  originalColumns_ = new int[numberColumns];
  numberColumns = 0;
  for (iColumn = 0; iColumn < originalNumberColumns; iColumn++) {
    int jColumn = original[iColumn];
    if (jColumn >= 0)
      originalColumns_[numberColumns++] = iColumn;
  }
  delete[] original;
  delete[] originalLower;
  delete[] originalUpper;

  deleteObjects();
  synchronizeModel(); // make sure everything that needs solver has it
  continuousSolver_ = nullptr;
  currentNumberCuts_ = 0;
  return feasible;
}
// Put back information into original model - after integerpresolve
void CbcModel::originalModel(CbcModel *presolvedModel, bool weak)
{
  solver_->copyParameters(*(presolvedModel->solver_));
  bestObjective_ = presolvedModel->bestObjective_;
  delete[] bestSolution_;
  findIntegers(true);
  if (presolvedModel->bestSolution_) {
    int numberColumns = getNumCols();
    int numberOtherColumns = presolvedModel->getNumCols();
    // bestSolution_ = new double[numberColumns];
    // set up map
    int *back = new int[numberColumns];
    int i;
    for (i = 0; i < numberColumns; i++)
      back[i] = -1;
    for (i = 0; i < numberOtherColumns; i++)
      back[presolvedModel->originalColumns_[i]] = i;
    int iColumn;
    // set ones in presolved model to values
    double *otherSolution = presolvedModel->bestSolution_;
    // const double * lower = getColLower();
    for (i = 0; i < numberIntegers_; i++) {
      iColumn = integerVariable_[i];
      int jColumn = back[iColumn];
      // bestSolution_[iColumn]=lower[iColumn];
      if (jColumn >= 0) {
        double value = floor(otherSolution[jColumn] + 0.5);
        solver_->setColLower(iColumn, value);
        solver_->setColUpper(iColumn, value);
        // bestSolution_[iColumn]=value;
      }
    }
    delete[] back;
    if (!weak) {
      // for now give up
      int save = numberCutGenerators_;
      numberCutGenerators_ = 0;
      bestObjective_ = 1.0e100;
      branchAndBound();
      numberCutGenerators_ = save;
    }
    if (bestSolution_) {
      // solve problem
      resolve(nullptr, 3);
      // should be feasible
      if (!currentSolution_)
        currentSolution_ = new double[numberColumns];
      testSolution_ = currentSolution_;
#ifndef NDEBUG
      int numberIntegerInfeasibilities;
      int numberObjectInfeasibilities;
      assert(feasibleSolution(numberIntegerInfeasibilities,
        numberObjectInfeasibilities));
#endif
    }
  } else {
    bestSolution_ = nullptr;
  }
  numberSolutions_ = presolvedModel->numberSolutions_;
  incumbentCount_.store(presolvedModel->incumbentCount_.load(std::memory_order_relaxed),
    std::memory_order_relaxed);
  numberHeuristicSolutions_ = presolvedModel->numberHeuristicSolutions_;
  numberNodes_ = presolvedModel->numberNodes_;
  numberIterations_ = presolvedModel->numberIterations_;
  status_ = presolvedModel->status_;
  secondaryStatus_ = presolvedModel->secondaryStatus_;
  synchronizeModel();
}
void CbcModel::setOptionalInteger(int index)
{
  OsiClpSolverInterface *clpSolver = dynamic_cast< OsiClpSolverInterface * >(solver_);
  if (clpSolver)
    clpSolver->setOptionalInteger(index);
  else
    solver_->setInteger(index);
}

bool CbcModel::stoppingCriterionReached() const
{
  return stoppingCriterionReachedImpl(true);
}

bool CbcModel::stoppingCriterionReachedImpl(bool checkMemory) const
{
  return isNodeLimitReached() || numberSolutions_ >= intParam_[CbcMaxNumSol]
    || stoppedOnGap_ || eventHappened_ || maximumSecondsReached()
    || (checkMemory && isMemoryLimitReached())
    || (numberSolutions_ && intParam_[CbcMaxNodesNotImproving] != COIN_INT_MAX
      && numberNodes_ - lastNodeImprovingFeasSol_ >= intParam_[CbcMaxNodesNotImproving])
    || (maximumNumberIterations_ >= 0 && numberIterations_ >= maximumNumberIterations_);
}

// Return true if maximum time reached
bool CbcModel::maximumSecondsReached() const
{
  double maxSeconds = getMaximumSeconds();
  if (maxSeconds > 0.99e8 && dblParam_[CbcMaxSecondsNotImproving] > 1.0e10)
    return false;
  double totalTime = getCurrentSeconds();
  bool hitMaxTime = (totalTime >= maxSeconds);
  if (numberSolutions_ && (!hitMaxTime)) {
    hitMaxTime = totalTime - lastTimeImprovingFeasSol_ >= dblParam_[CbcMaxSecondsNotImproving];
  }
  // In a sub tree, the parent's limits apply too. Only those are passed on
  // to the parent: this model's own limit can be one that should stop this
  // model alone, such as the -COIN_DBL_MAX that resolve() sets after an
  // abandoned LP.
  bool parentHit = false;
  if (parentModel_) {
    // In a sub tree
    parentHit = (totalTime >= parentModel_->getMaximumSeconds());
    if (numberSolutions_ && (!parentHit)) {
      double maxSecondsNotImprFS = parentModel_->getDblParam(CbcMaxSecondsNotImproving);
      parentHit = totalTime - lastTimeImprovingFeasSol_ >= maxSecondsNotImprFS;
    }
  }
  hitMaxTime = hitMaxTime || parentHit;
  if (hitMaxTime) {
    // Set eventHappened_ so will by-pass as much stuff as possible
    eventHappened_ = true;
    if (parentHit) {
      // need to set stuff
      // Multiple worker threads of this (possibly multi-threaded) model can
      // reach here concurrently and all try to propagate the same event to
      // the shared parentModel_ -- serialize with this model's own lock
      // (found racing by ThreadSanitizer between two of this model's own
      // worker threads). const_cast is safe: locking doesn't mutate any
      // logical state of *this, only serializes access to parentModel_.
      const_cast<CbcModel *>(this)->lockThread();
      parentModel_->sayEventHappened();
      parentModel_->setProblemStatus(1);
      parentModel_->setSecondaryStatus(4);
      const_cast<CbcModel *>(this)->unlockThread();
    }
  }
  return hitMaxTime;
}
// Check original model before it gets messed up
void CbcModel::checkModel()
{
  int iColumn;
  int numberColumns = getNumCols();
  const double *lower = getColLower();
  const double *upper = getColUpper();
  int setFlag = 65536;
  for (iColumn = 0; iColumn < numberColumns; iColumn++) {
    if (upper[iColumn] > lower[iColumn] + 1.0e-8) {
      double value;
      value = fabs(lower[iColumn]);
      if (floor(value + 0.5) != value) {
        setFlag = 0;
        break;
      }
      value = fabs(upper[iColumn]);
      if (floor(value + 0.5) != value) {
        setFlag = 0;
        break;
      }
    }
  }
  specialOptions_ |= setFlag;
}
static void flipSolver(OsiSolverInterface *solver, double newCutoff)
{
  if (solver) {
    double objValue = solver->getObjValue();
    double objectiveOffset;
    solver->setObjSense(-solver->getObjSense());
    solver->getDblParam(OsiObjOffset, objectiveOffset);
    solver->setDblParam(OsiObjOffset, -objectiveOffset);
    int numberColumns = solver->getNumCols();
    double *array = CoinCopyOfArray(solver->getObjCoefficients(), numberColumns);
    for (int i = 0; i < numberColumns; i++)
      array[i] = -array[i];
    solver->setObjective(array);
    delete[] array;
    solver->setDblParam(OsiDualObjectiveLimit, newCutoff);
    OsiClpSolverInterface *clpSolver = dynamic_cast< OsiClpSolverInterface * >(solver);
    if (clpSolver) {
      double *dj = clpSolver->getModelPtr()->dualColumnSolution();
      for (int i = 0; i < numberColumns; i++)
        dj[i] = -dj[i];
      int numberRows = clpSolver->getNumRows();
      double *pi = clpSolver->getModelPtr()->dualRowSolution();
      for (int i = 0; i < numberRows; i++)
        pi[i] = -pi[i];
      clpSolver->getModelPtr()->setObjectiveValue(-objValue);
    } else {
      // update values
      solver->resolve();
    }
  }
}
/*
  Flip direction of optimization on all models
*/
void CbcModel::flipModel()
{
  if (parentModel_)
    return;
  // I think cutoff is always minimization
  double cutoff = getCutoff();
  flipSolver(referenceSolver_, cutoff);
  flipSolver(atSolutionSolver_, cutoff);
  flipSolver(continuousSolver_, cutoff);
  flipSolver(solver_, cutoff);
  // flip interesting bit
  if ((moreSpecialOptions2_ & 67108864) == 0)
    moreSpecialOptions2_ |= 67108864;
  else
    moreSpecialOptions2_ &= ~67108864;
}
#ifdef CBC_KEEP_DEPRECATED
/* preProcess problem - replacing solver
   If makeEquality true then <= cliques converted to ==.
   Presolve will be done numberPasses times.

   Returns NULL if infeasible

   If makeEquality is 1 add slacks to get cliques,
   if 2 add slacks to get sos (but only if looks plausible) and keep sos info
*/
CglPreProcess *CbcModel::preProcess(int makeEquality, int numberPasses,
  int tuning)
{
  CglPreProcess *process = new CglPreProcess();
  // Default set of cut generators
  CglProbing generator1;
  generator1.setUsingObjective(true);
  generator1.setMaxPass(3);
  generator1.setMaxProbeRoot(solver_->getNumCols());
  generator1.setMaxElements(100);
  generator1.setMaxLookRoot(50);
  generator1.setRowCuts(3);
  // Add in generators
  process->addCutGenerator(&generator1);
  process->messageHandler()->setLogLevel(this->logLevel());
  /* model may not have created objects
       If none then create
    */
  if (!numberIntegers_ || !numberObjects_) {
    this->findIntegers(true, 1);
  }
  // Do SOS
  int i;
  int numberSOS2 = 0;
  for (i = 0; i < numberObjects_; i++) {
    CbcSOS *objSOS = dynamic_cast< CbcSOS * >(object_[i]);
    if (objSOS) {
      int type = objSOS->sosType();
      if (type == 2)
        numberSOS2++;
    }
  }
  if (numberSOS2) {
    // SOS
    int numberColumns = solver_->getNumCols();
    char *prohibited = new char[numberColumns];
    memset(prohibited, 0, numberColumns);
    for (i = 0; i < numberObjects_; i++) {
      CbcSOS *objSOS = dynamic_cast< CbcSOS * >(object_[i]);
      if (objSOS) {
        int type = objSOS->sosType();
        if (type == 2) {
          int n = objSOS->numberMembers();
          const int *which = objSOS->members();
          for (int j = 0; j < n; j++) {
            int iColumn = which[j];
            prohibited[iColumn] = 1;
          }
        }
      }
    }
    process->passInProhibited(prohibited, numberColumns);
    delete[] prohibited;
  }
  // Tell solver we are in Branch and Cut
  solver_->setHintParam(OsiDoInBranchAndCut, true, OsiHintDo);
  setPreProcessingMode(solver_, 1);
  OsiSolverInterface *newSolver = process->preProcessNonDefault(
    *solver_, makeEquality, numberPasses, tuning);
  // Tell solver we are not in Branch and Cut
  solver_->setHintParam(OsiDoInBranchAndCut, false, OsiHintDo);
  setPreProcessingMode(solver_, 0);
  if (newSolver) {
    setPreProcessingMode(newSolver, 0);
    int numberOriginalObjects = numberObjects_;
    OsiSolverInterface *originalSolver = solver_;
    solver_ = newSolver->clone(); // clone as process owns solver
    // redo sequence
    numberIntegers_ = 0;
    int numberColumns = solver_->getNumCols();
    int nOrig = originalSolver->getNumCols();
    const int *originalColumns = process->originalColumns();
    // allow for cliques etc
    nOrig = std::max(nOrig, originalColumns[numberColumns - 1] + 1);
    OsiObject **originalObject = object_;
    // object number or -1
    int *temp = new int[nOrig];
    int iColumn;
    for (iColumn = 0; iColumn < nOrig; iColumn++)
      temp[iColumn] = -1;
    int iObject;
    numberObjects_ = 0;
    int nNonInt = 0;
    for (iObject = 0; iObject < numberOriginalObjects; iObject++) {
      iColumn = originalObject[iObject]->columnNumber();
      if (iColumn < 0) {
        nNonInt++;
      } else {
        temp[iColumn] = iObject;
      }
    }
    int numberNewIntegers = 0;
    int numberOldIntegers = 0;
    int numberOldOther = 0;
    for (iColumn = 0; iColumn < numberColumns; iColumn++) {
      int jColumn = originalColumns[iColumn];
      if (temp[jColumn] >= 0) {
        int iObject = temp[jColumn];
        CbcSimpleInteger *obj = dynamic_cast< CbcSimpleInteger * >(originalObject[iObject]);
        if (obj)
          numberOldIntegers++;
        else
          numberOldOther++;
      } else if (isInteger(iColumn)) {
        numberNewIntegers++;
      }
    }
    /*
          Allocate an array to hold the indices of the integer variables.
          Make a large enough array for all objects
        */
    numberObjects_ = numberNewIntegers + numberOldIntegers + numberOldOther + nNonInt;
    object_ = new OsiObject *[numberObjects_];
    delete[] integerVariable_;
    integerVariable_ = new int[numberNewIntegers + numberOldIntegers];
    /*
          Walk the variables again, filling in the indices and creating objects
       for the integer variables. Initially, the objects hold the index and
       upper & lower bounds.
        */
    numberIntegers_ = 0;
    int n = originalColumns[numberColumns - 1] + 1;
    int *backward = new int[n];
    int i;
    for (i = 0; i < n; i++)
      backward[i] = -1;
    for (i = 0; i < numberColumns; i++)
      backward[originalColumns[i]] = i;
    for (iColumn = 0; iColumn < numberColumns; iColumn++) {
      int jColumn = originalColumns[iColumn];
      if (temp[jColumn] >= 0) {
        int iObject = temp[jColumn];
        CbcSimpleInteger *obj = dynamic_cast< CbcSimpleInteger * >(originalObject[iObject]);
        if (obj) {
          object_[numberIntegers_] = originalObject[iObject]->clone();
          // redo ids etc
          // object_[numberIntegers_]->resetSequenceEtc(numberColumns,originalColumns);
          object_[numberIntegers_]->resetSequenceEtc(numberColumns, backward);
          integerVariable_[numberIntegers_++] = iColumn;
        }
      } else if (isInteger(iColumn)) {
        object_[numberIntegers_] = new CbcSimpleInteger(this, iColumn);
        integerVariable_[numberIntegers_++] = iColumn;
      }
    }
    delete[] backward;
    numberObjects_ = numberIntegers_;
    // Now append other column stuff
    for (iColumn = 0; iColumn < numberColumns; iColumn++) {
      int jColumn = originalColumns[iColumn];
      if (temp[jColumn] >= 0) {
        int iObject = temp[jColumn];
        CbcSimpleInteger *obj = dynamic_cast< CbcSimpleInteger * >(originalObject[iObject]);
        if (!obj) {
          object_[numberObjects_] = originalObject[iObject]->clone();
          // redo ids etc
          CbcObject *obj = dynamic_cast< CbcObject * >(object_[numberObjects_]);
          assert(obj);
          obj->redoSequenceEtc(this, numberColumns, originalColumns);
          numberObjects_++;
        }
      }
    }
    // now append non column stuff
    for (iObject = 0; iObject < numberOriginalObjects; iObject++) {
      iColumn = originalObject[iObject]->columnNumber();
      if (iColumn < 0) {
        object_[numberObjects_] = originalObject[iObject]->clone();
        // redo ids etc
        CbcObject *obj = static_cast< CbcObject * >(object_[numberObjects_]);
        assert(obj);
        obj->redoSequenceEtc(this, numberColumns, originalColumns);
        numberObjects_++;
      }
      delete originalObject[iObject];
    }
    delete[] originalObject;
    delete[] temp;
    if (!numberObjects_)
      handler_->message(CBC_NOINT, messages_) << CoinMessageEol;
    return process;
  } else {
    // infeasible
    delete process;
    return nullptr;
  }
}
/* Does postprocessing - original solver back.
   User has to delete process */
void CbcModel::postProcess(CglPreProcess *process)
{
  process->postProcess(*solver_);
  delete solver_;
  solver_ = process->originalModel();
}

/* Process root node and return a strengthened model

The method assumes that initialSolve() has been called to solve the
LP relaxation. It processes the root node and then returns a pointer
to the strengthened model (or NULL if infeasible)
*/
OsiSolverInterface *CbcModel::strengthenedModel()
{
  /*
      Switch off heuristics
    */
  int saveNumberHeuristics = numberHeuristics_;
  numberHeuristics_ = 0;
  /*
      Scan the variables, noting the integer variables. Create an
      CbcSimpleInteger object for each integer variable.
    */
  findIntegers(false);
  /*
      Ensure that objects on the lists of OsiObjects, heuristics, and cut
      generators attached to this model all refer to this model.
    */
  synchronizeModel();

  // Set so we can tell we are in initial phase in resolve
  continuousObjective_ = -COIN_DBL_MAX;
  /*
      Solve the relaxation.

      Apparently there are circumstances where this will be non-trivial ---
     i.e., we've done something since initialSolve that's trashed the solution
     to the continuous relaxation.
    */
  bool feasible = resolve(nullptr, 0) != 0;
  /*
      If the linear relaxation of the root is infeasible, bail out now.
     Otherwise, continue with processing the root node.
    */
  if (!feasible) {
    handler_->message(CBC_INFEAS, messages_) << CoinMessageEol;
    return nullptr;
  }
  // Save objective (just so user can access it)
  originalContinuousObjective_ = solver_->getObjValue();

  /*
      Begin setup to process a feasible root node.
    */
  bestObjective_ = std::min(bestObjective_, 1.0e50);
  numberSolutions_ = 0;
  incumbentCount_ = 0;
  numberHeuristicSolutions_ = 0;
  // Everything is minimization
  double cutoff = getCutoff();
  double direction = solver_->getObjSenseInCbc();
  if (cutoff < 1.0e20 && direction < 0.0)
    messageHandler()->message(CBC_CUTOFF_WARNING1, messages())
      << cutoff << -cutoff << CoinMessageEol;
  if (cutoff > bestObjective_)
    cutoff = bestObjective_;
  setCutoff(cutoff);
  /*
      We probably already have a current solution, but just in case ...
    */
  int numberColumns = getNumCols();
  if (!currentSolution_)
    currentSolution_ = new double[numberColumns];
  testSolution_ = currentSolution_;
  /*
      Create a copy of the solver, thus capturing the original (root node)
      constraint system (aka the continuous system).
    */
  continuousSolver_ = solver_->clone();
  numberRowsAtContinuous_ = getNumRows();
  /*
      Check the objective to see if we can deduce a nontrivial increment. If
      it's better than the current value for CbcCutoffIncrement, it'll be
      installed.
    */
  analyzeObjective();
  /*
      Set up for cut generation. addedCuts_ holds the cuts which are relevant
     for the active subproblem. whichGenerator will be used to record the
     generator that produced a given cut.
    */
  maximumWhich_ = INITIAL_MAXIMUM_WHICH;
  delete[] whichGenerator_;
  whichGenerator_ = new int[maximumWhich_];
  maximumNumberCuts_ = 0;
  currentNumberCuts_ = 0;
  delete[] addedCuts_;
  addedCuts_ = nullptr;
  /*
    Generate cuts at the root node and reoptimise. solveWithCuts does the heavy
    lifting. It will iterate a generate/reoptimise loop (including reduced cost
    fixing) until no cuts are generated, the change in objective falls off,  or
    the limit on the number of rounds of cut generation is exceeded.

    At the end of all this, any cuts will be recorded in cuts and also
    installed in the solver's constraint system. We'll have reoptimised, and
    removed any slack cuts (numberOldActiveCuts_ and numberNewCuts_ have been
    adjusted accordingly).

    Tell cut generators they can be a bit more aggressive at root node

    */
  int iCutGenerator;
  for (iCutGenerator = 0; iCutGenerator < numberCutGenerators_;
    iCutGenerator++) {
    CglCutGenerator *generator = generator_[iCutGenerator]->generator();
    generator->setAggressiveness(generator->getAggressiveness() + 100);
  }
  OsiCuts cuts;
  numberOldActiveCuts_ = 0;
  numberNewCuts_ = 0;
  {
    int iObject;
    int numberUnsatisfied = 0;
    memcpy(currentSolution_, solver_->getColSolution(),
      numberColumns * sizeof(double));

    // point to useful information
    OsiBranchingInformation usefulInfo = usefulInformation();
    for (iObject = 0; iObject < numberObjects_; iObject++) {
      double infeasibility = object_[iObject]->checkInfeasibility(&usefulInfo);
      if (infeasibility)
        numberUnsatisfied++;
    }
    if (numberUnsatisfied) {
      feasible = solveWithCuts(cuts, maximumCutPassesAtRoot_, nullptr);
    }
  }
  /*
      We've taken the continuous relaxation as far as we can.
    */

  OsiSolverInterface *newSolver = nullptr;
  if (feasible) {
    // make copy of current solver
    newSolver = solver_->clone();
  }
  /*
      Clean up dangling objects. continuousSolver_ may already be toast.
    */
  delete[] whichGenerator_;
  whichGenerator_ = nullptr;
  delete[] walkback_;
  walkback_ = nullptr;
  delete[] lastNodeInfo_;
  lastNodeInfo_ = nullptr;
  delete[] lastNumberCuts_;
  lastNumberCuts_ = nullptr;
  delete[] lastCut_;
  lastCut_ = nullptr;
  delete[] addedCuts_;
  addedCuts_ = nullptr;
  if (continuousSolver_) {
    delete continuousSolver_;
    continuousSolver_ = nullptr;
  }
  /*
      Destroy global cuts by replacing with an empty OsiCuts object.
    */
  globalCuts_ = OsiCuts();
  delete globalConflictCuts_;
  globalConflictCuts_ = nullptr;
  numberHeuristics_ = saveNumberHeuristics;

  return newSolver;
}
/*  create a submodel from partially fixed problem

The method creates a new clean model with given bounds.
*/
CbcModel *CbcModel::cleanModel(const double *lower, const double *upper)
{
  OsiSolverInterface *solver = continuousSolver_->clone();

  int numberIntegers = numberIntegers_;
  const int *integerVariable = integerVariable_;

  int i;
  for (i = 0; i < numberIntegers; i++) {
    int iColumn = integerVariable[i];
    const OsiObject *object = object_[i];
#ifndef NDEBUG
    const CbcSimpleInteger *integerObject = dynamic_cast< const CbcSimpleInteger * >(object);
    assert(integerObject);
#else
    const CbcSimpleInteger *integerObject = static_cast< const CbcSimpleInteger * >(object);
#endif
    // get original bounds
    double originalLower = integerObject->originalLowerBound();
    double originalUpper = integerObject->originalUpperBound();
    solver->setColLower(iColumn, std::max(lower[iColumn], originalLower));
    solver->setColUpper(iColumn, std::min(upper[iColumn], originalUpper));
  }
  CbcModel *model = new CbcModel(*solver);
  // off some messages
  if (handler_->logLevel() <= 1) {
    model->messagesPointer()->setDetailMessage(3, 9);
    model->messagesPointer()->setDetailMessage(3, 6);
    model->messagesPointer()->setDetailMessage(3, 4);
    model->messagesPointer()->setDetailMessage(3, 1);
    model->messagesPointer()->setDetailMessage(3, 13);
    model->messagesPointer()->setDetailMessage(3, 14);
    model->messagesPointer()->setDetailMessage(3, 3007);
  }
  // Cuts
  for (i = 0; i < numberCutGenerators_; i++) {
    int howOften = generator_[i]->howOftenInSub();
    if (howOften > -100) {
      CbcCutGenerator *generator = virginGenerator_[i];
      CglCutGenerator *cglGenerator = generator->generator();
      model->addCutGenerator(
        cglGenerator, howOften, generator->cutGeneratorName(),
        generator->normal(), generator->atSolution(),
        generator->whenInfeasible(), -100, generator->whatDepthInSub(), -1);
    }
  }
  double cutoff = getCutoff();
  model->setCutoff(cutoff);
  return model;
}
/* Invoke the branch & cut algorithm on partially fixed problem

   The method uses a subModel created by cleanModel. The search
   ends when the tree is exhausted or maximum nodes is reached.

   If better solution found then it is saved.

   Returns 0 if search completed and solution, 1 if not completed and solution,
   2 if completed and no solution, 3 if not completed and no solution.

   Normally okay to do subModel immediately followed by subBranchandBound
   (== other form of subBranchAndBound)
   but may need to get at model for advanced features.

   Deletes model

*/

int CbcModel::subBranchAndBound(CbcModel *model, CbcModel *presolvedModel,
  int maximumNodes)
{
  int i;
  double cutoff = model->getCutoff();
  CbcModel *model2;
  if (presolvedModel)
    model2 = presolvedModel;
  else
    model2 = model;
  // Do complete search

  for (i = 0; i < numberHeuristics_; i++) {
    model2->addHeuristic(heuristic_[i]);
    model2->heuristic(i)->resetModel(model2);
  }
  // Definition of node choice
  model2->setNodeComparison(nodeCompare_->clone());
  // model2->solver()->setHintParam(OsiDoReducePrint,true,OsiHintTry);
  model2->messageHandler()->setLogLevel(std::max(0, handler_->logLevel() - 1));
  // model2->solver()->messageHandler()->setLogLevel(2);
  model2->setMaximumCutPassesAtRoot(maximumCutPassesAtRoot_);
  model2->setPrintFrequency(50);
  model2->setIntParam(CbcModel::CbcMaxNumNode, maximumNodes);
  model2->branchAndBound();
  delete model2->nodeComparison();
  if (model2->getMinimizationObjValue() > cutoff) {
    // no good
    if (model != model2)
      delete model2;
    delete model;
    return 2;
  }
  if (model != model2) {
    // get back solution
    model->originalModel(model2, false);
    delete model2;
  }
  int status;
  if (model->getMinimizationObjValue() < cutoff && model->bestSolution()) {
    double objValue = model->getObjValue();
    const double *solution = model->bestSolution();
    setBestSolution(CBC_TREE_SOL, objValue, solution);
    status = 0;
  } else {
    status = 2;
  }
  if (model->status())
    status++; // not finished search
  delete model;
  return status;
}
/* Invoke the branch & cut algorithm on partially fixed problem

The method creates a new model with given bounds, presolves it
then proceeds to explore the branch & cut search tree. The search
ends when the tree is exhausted or maximum nodes is reached.
Returns 0 if search completed and solution, 1 if not completed and solution,
2 if completed and no solution, 3 if not completed and no solution.
*/
int CbcModel::subBranchAndBound(const double *lower, const double *upper,
  int maximumNodes)
{
  OsiSolverInterface *solver = continuousSolver_->clone();

  int numberIntegers = numberIntegers_;
  const int *integerVariable = integerVariable_;

  int i;
  for (i = 0; i < numberIntegers; i++) {
    int iColumn = integerVariable[i];
    const OsiObject *object = object_[i];
#ifndef NDEBUG
    const CbcSimpleInteger *integerObject = dynamic_cast< const CbcSimpleInteger * >(object);
    assert(integerObject);
#else
    const CbcSimpleInteger *integerObject = static_cast< const CbcSimpleInteger * >(object);
#endif
    // get original bounds
    double originalLower = integerObject->originalLowerBound();
    double originalUpper = integerObject->originalUpperBound();
    solver->setColLower(iColumn, std::max(lower[iColumn], originalLower));
    solver->setColUpper(iColumn, std::min(upper[iColumn], originalUpper));
  }
  CbcModel model(*solver);
  // off some messages
  if (handler_->logLevel() <= 1) {
    model.messagesPointer()->setDetailMessage(3, 9);
    model.messagesPointer()->setDetailMessage(3, 6);
    model.messagesPointer()->setDetailMessage(3, 4);
    model.messagesPointer()->setDetailMessage(3, 1);
    model.messagesPointer()->setDetailMessage(3, 3007);
  }
  double cutoff = getCutoff();
  model.setCutoff(cutoff);
  // integer presolve
  CbcModel *model2 = model.integerPresolve(false);
  if (!model2 || !model2->getNumRows()) {
    delete model2;
    delete solver;
    return 2;
  }
  if (handler_->logLevel() > 1)
    printf("Reduced model has %d rows and %d columns\n", model2->getNumRows(),
      model2->getNumCols());
  // Do complete search

  // Cuts
  for (i = 0; i < numberCutGenerators_; i++) {
    int howOften = generator_[i]->howOftenInSub();
    if (howOften > -100) {
      CbcCutGenerator *generator = virginGenerator_[i];
      CglCutGenerator *cglGenerator = generator->generator();
      model2->addCutGenerator(
        cglGenerator, howOften, generator->cutGeneratorName(),
        generator->normal(), generator->atSolution(),
        generator->whenInfeasible(), -100, generator->whatDepthInSub(), -1);
    }
  }
  for (i = 0; i < numberHeuristics_; i++) {
    model2->addHeuristic(heuristic_[i]);
    model2->heuristic(i)->resetModel(model2);
  }
  // Definition of node choice
  model2->setNodeComparison(nodeCompare_->clone());
  // model2->solver()->setHintParam(OsiDoReducePrint,true,OsiHintTry);
  model2->messageHandler()->setLogLevel(std::max(0, handler_->logLevel() - 1));
  // model2->solver()->messageHandler()->setLogLevel(2);
  model2->setMaximumCutPassesAtRoot(maximumCutPassesAtRoot_);
  model2->setPrintFrequency(50);
  model2->setIntParam(CbcModel::CbcMaxNumNode, maximumNodes);
  model2->branchAndBound();
  delete model2->nodeComparison();
  if (model2->getMinimizationObjValue() > cutoff) {
    // no good
    delete model2;
    delete solver;
    return 2;
  }
  // get back solution
  model.originalModel(model2, false);
  delete model2;
  int status;
  if (model.getMinimizationObjValue() < cutoff && model.bestSolution()) {
    double objValue = model.getObjValue();
    const double *solution = model.bestSolution();
    setBestSolution(CBC_TREE_SOL, objValue, solution);
    status = 0;
  } else {
    status = 2;
  }
  if (model.status())
    status++; // not finished search
  delete solver;
  return status;
}
#endif
static void *doRootCbcThread(void *voidInfo)
{
  rootBundle *bundle = reinterpret_cast< rootBundle * >(voidInfo);
  CbcModel *model = bundle->model;
  OsiClpSolverInterface *clpSolver = dynamic_cast< OsiClpSolverInterface * >(model->solver());
  char general[200];
  if (clpSolver) {
    sprintf(general, "Starting multiple root solver %d", bundle->iModel + 1);
    model->messageHandler()->message(CBC_GENERAL,
      model->messages())
      << general << CoinMessageEol;
    clpSolver->setHintParam(OsiDoReducePrint, true, OsiHintTry);
    ClpSimplex *simplex = clpSolver->getModelPtr();
    int logLevel = simplex->logLevel();
    if (logLevel <= 1)
      simplex->setLogLevel(0);
    simplex->dual();
    simplex->setLogLevel(logLevel);
    clpSolver->setWarmStart(nullptr);
  } else {
    model->initialSolve();
    sprintf(general, "Solver did %d iterations in initialSolve\n",
      model->solver()->getIterationCount());
    model->messageHandler()->message(CBC_GENERAL, model->messages())
      << general << CoinMessageEol;
  }
  // switch off nauty
#ifdef CBC_HAS_NAUTY
  int newOptions = model->moreSpecialOptions2();
  newOptions &= ~(128 | 256);
  model->setMoreSpecialOptions2(newOptions);
#endif
  model->branchAndBound();
  sprintf(general, "Ending multiple root solver %d", bundle->iModel + 1);
  model->messageHandler()->message(CBC_GENERAL,
    model->messages())
    << general << CoinMessageEol;
  return nullptr;
}
OsiRowCut *CbcModel::conflictCut(const OsiSolverInterface *solver,
  bool &localCuts)
{
  OsiRowCut *cut = nullptr;
  localCuts = false;
  const OsiClpSolverInterface *clpSolver = dynamic_cast< const OsiClpSolverInterface * >(solver);
  if (clpSolver && topOfTree_) {
    int debugMode = 0;
    const double *originalLower = topOfTree_->lower();
    const double *originalUpper = topOfTree_->upper();
    int typeCut = 1;
    ClpSimplex *simplex = clpSolver->getModelPtr();
    assert(simplex->status() == 1);
    if (simplex->ray()) {
      {
        int numberRows = simplex->numberRows();
        double *saveRay = CoinCopyOfArray(simplex->ray(), numberRows);
#define SAFE_RAY
#ifdef SAFE_RAY
        ClpSimplex &tempSimplex = *simplex;
#else
        ClpSimplex tempSimplex = *simplex;
#endif
        int logLevel = simplex->logLevel();
        tempSimplex.setLogLevel(63);
        tempSimplex.scaling(0);
        tempSimplex.dual();
        tempSimplex.setLogLevel(logLevel);
        if (!tempSimplex.numberIterations()) {
          double *ray = tempSimplex.ray();
          int nBad = 0;
          for (int i = 0; i < numberRows; i++) {
            if (fabs(ray[i] - saveRay[i]) > 1.0e-3) {
              if (debugMode)
                printf("row %d true %g bad %g - diff %g\n", i, ray[i],
                  saveRay[i], ray[i] - saveRay[i]);
              nBad++;
            }
          }
          if (nBad)
            printf("%d mismatch crunch ray values\n", nBad);
        }
        delete[] saveRay;
      }
      // make sure we use non-scaled versions
      ClpPackedMatrix *saveMatrix = simplex->swapScaledMatrix(nullptr);
      double *saveScale = simplex->swapRowScale(nullptr);
      // printf("Could do normal cut\n");
      // could use existing arrays
      int numberRows = simplex->numberRows();
      int numberColumns = simplex->numberColumns();
      double *farkas = new double[2 * numberColumns + numberRows];
      double *bound = farkas + numberColumns;
      double *effectiveRhs = bound + numberColumns;
      // sign as internally for dual - so swap if primal
      /*const*/ double *ray = simplex->ray();
      // have to get rid of local cut rows
      if (whichGenerator_) {
        const int *whichGenerator = whichGenerator_ - numberRowsAtContinuous_;
        int badRows = 0;
        for (int iRow = numberRowsAtContinuous_; iRow < numberRows; iRow++) {
          int iType = whichGenerator[iRow];
          if ((iType >= 0 && iType < 20000)) {
            if (fabs(ray[iRow]) > 1.0e-10) {
              badRows++;
            } else {
              ray[iRow] = 0.0;
            }
          }
        }
        if (badRows) {
          if ((debugMode & 1) != 0)
            printf("%d rows from local cuts\n", badRows);
          localCuts = true;
        }
      }
      // get farkas row
      memset(farkas, 0, (2 * numberColumns + numberRows) * sizeof(double));
      simplex->transposeTimes(-1.0, ray, farkas);
      // const char * integerInformation = simplex->integerType_;
      // assert (integerInformation);

      int sequenceOut = simplex->sequenceOut();
      // Put nonzero bounds in bound
      const double *columnLower = simplex->columnLower();
      const double *columnUpper = simplex->columnUpper();
      int numberBad = 0;
      for (int i = 0; i < numberColumns; i++) {
        double value = farkas[i];
        double boundValue = 0.0;
        if (simplex->getStatus(i) == ClpSimplex::basic) {
          // treat as zero if small
          if (fabs(value) < 1.0e-8) {
            value = 0.0;
            farkas[i] = 0.0;
          }
          if (value) {
            // printf("basic %d direction %d farkas %g\n",
            //	   i,simplex->directionOut(),value);
            if (value < 0.0)
              boundValue = columnLower[i];
            else
              boundValue = columnUpper[i];
          }
        } else if (fabs(value) > 1.0e-10) {
          if (value < 0.0)
            boundValue = columnLower[i];
          else
            boundValue = columnUpper[i];
        }
        bound[i] = boundValue;
        if (fabs(boundValue) > 1.0e10)
          numberBad++;
      }
      const double *rowLower = simplex->rowLower();
      const double *rowUpper = simplex->rowUpper();
      // int pivotRow = simplex->spareIntArray_[3];
      // bool badPivot=pivotRow<0;
      for (int i = 0; i < numberRows; i++) {
        double value = ray[i];
        double rhsValue = 0.0;
        if (simplex->getRowStatus(i) == ClpSimplex::basic) {
          // treat as zero if small
          if (fabs(value) < 1.0e-8) {
            value = 0.0;
            ray[i] = 0.0;
          }
          if (value) {
            // printf("row basic %d direction %d ray %g\n",
            //	   i,simplex->directionOut(),value);
            if (value < 0.0)
              rhsValue = rowLower[i];
            else
              rhsValue = rowUpper[i];
          }
        } else if (fabs(value) > 1.0e-10) {
          if (value < 0.0)
            rhsValue = rowLower[i];
          else
            rhsValue = rowUpper[i];
        }
        effectiveRhs[i] = rhsValue;
      }
      simplex->times(-1.0, bound, effectiveRhs);
      simplex->swapRowScale(saveScale);
      simplex->swapScaledMatrix(saveMatrix);
      double bSum = 0.0;
      for (int i = 0; i < numberRows; i++) {
        bSum += effectiveRhs[i] * ray[i];
      }
      if (numberBad || bSum > -1.0e-4) {
#ifndef NDEBUG
        printf("bad BOUND bSum %g  - %d bad\n", bSum, numberBad);
#endif
      } else {
        const char *integerInformation = simplex->integerInformation();
        assert(integerInformation);
        int *conflict = new int[numberColumns];
        double *sort = new double[numberColumns];
        double relax = 0.0;
        int nConflict = 0;
        int nOriginal = 0;
        int nFixed = 0;
        for (int iColumn = 0; iColumn < numberColumns; iColumn++) {
          if (integerInformation[iColumn]) {
            if ((debugMode & 1) != 0)
              printf("%d status %d %g <= %g <=%g (orig %g, %g) farkas %g\n",
                iColumn, simplex->getStatus(iColumn), columnLower[iColumn],
                simplex->primalColumnSolution()[iColumn],
                columnUpper[iColumn], originalLower[iColumn],
                originalUpper[iColumn], farkas[iColumn]);
            double gap = originalUpper[iColumn] - originalLower[iColumn];
            if (!gap)
              continue;
            if (gap == columnUpper[iColumn] - columnLower[iColumn])
              nOriginal++;
            if (columnUpper[iColumn] == columnLower[iColumn])
              nFixed++;
            if (fabs(farkas[iColumn]) < 1.0e-15) {
              farkas[iColumn] = 0.0;
              continue;
            }
            // temp
            if (originalLower[iColumn] == columnLower[iColumn]) {
              if (farkas[iColumn] > 0.0 && (simplex->getStatus(iColumn) == ClpSimplex::atUpperBound || simplex->getStatus(iColumn) == ClpSimplex::isFixed || iColumn == sequenceOut)) {
                // farkas is positive - add to list
                gap = originalUpper[iColumn] - columnUpper[iColumn];
                if (gap) {
                  sort[nConflict] = -farkas[iColumn] * gap;
                  conflict[nConflict++] = iColumn;
                }
                // assert (gap>columnUpper[iColumn]-columnLower[iColumn]);
              }
            } else if (originalUpper[iColumn] == columnUpper[iColumn]) {
              if (farkas[iColumn] < 0.0 && (simplex->getStatus(iColumn) == ClpSimplex::atLowerBound || simplex->getStatus(iColumn) == ClpSimplex::isFixed || iColumn == sequenceOut)) {
                // farkas is negative - add to list
                gap = columnLower[iColumn] - originalLower[iColumn];
                if (gap) {
                  sort[nConflict] = farkas[iColumn] * gap;
                  conflict[nConflict++] = iColumn;
                }
                // assert (gap>columnUpper[iColumn]-columnLower[iColumn]);
              }
            } else {
              // can't use
              if (farkas[iColumn] < 0.0) {
                assert(originalLower[iColumn] - columnLower[iColumn] <= 0.0);
                // farkas is negative - relax lower bound all way
                relax += farkas[iColumn] * (originalLower[iColumn] - columnLower[iColumn]);
              } else {
                assert(originalUpper[iColumn] - columnUpper[iColumn] >= 0.0);
                // farkas is positive - relax upper bound all way
                relax += farkas[iColumn] * (originalUpper[iColumn] - columnUpper[iColumn]);
              }
            }
            assert(relax >= 0.0);
          } else {
            // not integer - but may have been got at
            double gap = originalUpper[iColumn] - originalLower[iColumn];
            if (gap > columnUpper[iColumn] - columnLower[iColumn]) {
              // can't use
              if (farkas[iColumn] < 0.0) {
                assert(originalLower[iColumn] - columnLower[iColumn] <= 0.0);
                // farkas is negative - relax lower bound all way
                relax += farkas[iColumn] * (originalLower[iColumn] - columnLower[iColumn]);
              } else {
                assert(originalUpper[iColumn] - columnUpper[iColumn] >= 0.0);
                // farkas is positive - relax upper bound all way
                relax += farkas[iColumn] * (originalUpper[iColumn] - columnUpper[iColumn]);
              }
            }
          }
        }
        if (relax + bSum > -1.0e-4 || !nConflict) {
          if (relax + bSum > -1.0e-4) {
#ifndef NDEBUG
            printf("General integers relax bSum to %g\n", relax + bSum);
#endif
          } else {
            printf("All variables relaxed and still infeasible - what does "
                   "this mean?\n");
            int nR = 0;
            for (int i = 0; i < numberRows; i++) {
              if (fabs(ray[i]) > 1.0e-10)
                nR++;
              else
                ray[i] = 0.0;
            }
            int nC = 0;
            for (int i = 0; i < numberColumns; i++) {
              if (fabs(farkas[i]) > 1.0e-10)
                nC++;
              else
                farkas[i] = 0.0;
            }
            if (nR < 3 && nC < 5) {
              printf("BAD %d nonzero rows, %d nonzero columns\n", nR, nC);
            }
          }
        } else {
          printf("BOUNDS violation bSum %g (relaxed %g) - %d at original "
                 "bounds, %d fixed - %d in conflict\n",
            bSum, relax + bSum, nOriginal, nFixed, nConflict);
          CoinSort_2(sort, sort + nConflict, conflict);
          int nC = nConflict;
          bSum += relax;
          double saveBsum = bSum;
          while (nConflict) {
            // int iColumn=conflict[nConflict-1];
            double change = -sort[nConflict - 1];
            if (bSum + change > -1.0e-4)
              break;
            nConflict--;
            bSum += change;
          }
          if (!nConflict) {
            int nR = 0;
            for (int i = 0; i < numberRows; i++) {
              if (fabs(ray[i]) > 1.0e-10)
                nR++;
              else
                ray[i] = 0.0;
            }
            int nC = 0;
            for (int i = 0; i < numberColumns; i++) {
              if (fabs(farkas[i]) > 1.0e-10)
                nC++;
              else
                farkas[i] = 0.0;
            }
            if (nR < 3 && nC < 5) {
              printf("BAD2 %d nonzero rows, %d nonzero columns\n", nR, nC);
            }
          }
          // no point doing if no reduction (or big?) ?
          if (nConflict < nC + 1 && nConflict < 500) {
            cut = new OsiRowCut();
            cut->setUb(COIN_DBL_MAX);
            if (!typeCut) {
              double lo = 1.0;
              for (int i = 0; i < nConflict; i++) {
                int iColumn = conflict[i];
                if (originalLower[iColumn] == columnLower[iColumn]) {
                  // must be at least one higher
                  sort[i] = 1.0;
                  lo += originalLower[iColumn];
                } else {
                  // must be at least one lower
                  sort[i] = -1.0;
                  lo -= originalUpper[iColumn];
                }
              }
              cut->setLb(lo);
              cut->setRow(nConflict, conflict, sort);
              printf("CUT has %d (started at %d) - final bSum %g\n", nConflict,
                nC, bSum);
            } else {
              // just save for use later
              // first take off small
              int nC2 = nC;
              while (nC2) {
                // int iColumn=conflict[nConflict-1];
                double change = -sort[nC2 - 1];
                if (saveBsum + change > -1.0e-4 || change > 1.0e-4)
                  break;
                nC2--;
                saveBsum += change;
              }
              cut->setLb(saveBsum);
              for (int i = 0; i < nC2; i++) {
                int iColumn = conflict[i];
                sort[i] = farkas[iColumn];
              }
              cut->setRow(nC2, conflict, sort);
              printf("Stem CUT has %d (greedy %d - with small %d) - saved bSum "
                     "%g final greedy bSum %g\n",
                nC2, nConflict, nC, saveBsum, bSum);
            }
          }
        }
        delete[] conflict;
        delete[] sort;
      }
      delete[] farkas;
    } else {
      printf("No dual ray\n");
    }
  }
  return cut;
}

void CbcModel::setMIPStart(int count, const char **colNames,
  const double colValues[])
{
  mipStart_.clear();
  for (int i = 0; (i < count); ++i)
    mipStart_.push_back(
      std::pair< std::string, double >(std::string(colNames[i]), colValues[i]));
}
#ifdef CBC_HAS_NAUTY
// get rid of all
void CbcModel::zapSymmetry()
{
  delete symmetryInfo_;
  symmetryInfo_ = nullptr;
}
#endif
/* Add SOS info to solver -
   Overwrites SOS information in solver with information
   in CbcModel.  Has no effect with some solvers.
   Also updates integer info. */
void CbcModel::addSOSEtcToSolver()
{
  // at present just for OsiClp
  OsiClpSolverInterface *clpSolver = dynamic_cast< OsiClpSolverInterface * >(solver_);
  if (clpSolver) {
    int numberColumns = clpSolver->getNumCols();
    for (int i = 0; i < numberColumns; i++)
      clpSolver->setContinuous(i);
    int nOdd = 0;
    int numberSOS = 0;
    for (int i = 0; i < numberObjects_; i++) {
      CbcObject *obj = dynamic_cast< CbcObject * >(object_[i]);
      CbcSimpleInteger *thisInt = dynamic_cast< CbcSimpleInteger * >(obj);
      OsiSOS *objSOS1 = dynamic_cast< OsiSOS * >(obj);
      CbcSOS *objSOS2 = dynamic_cast< CbcSOS * >(obj);
      if (thisInt) {
        clpSolver->setInteger(thisInt->columnNumber());
      } else if (objSOS1) {
        numberSOS++;
      } else if (objSOS2) {
        numberSOS++;
      } else {
        nOdd++;
      }
    }
    if (nOdd) {
      char general[200];
      sprintf(general, "%d objects not SOS or Integer - can't move to Osi",
        nOdd);
      messageHandler()->message(CBC_GENERAL, messages())
        << general << CoinMessageEol;
    }
    if (numberSOS) {
      CoinSet *setInfo = new CoinSet[numberSOS];
      numberSOS = 0;
      for (int i = 0; i < numberObjects_; i++) {
        CbcObject *obj = dynamic_cast< CbcObject * >(object_[i]);
        OsiSOS *objSOS1 = dynamic_cast< OsiSOS * >(obj);
        CbcSOS *objSOS2 = dynamic_cast< CbcSOS * >(obj);
        if (objSOS1 || objSOS2) {
          int numberMembers;
          const int *members;
          int type;
          const double *weights;
          if (objSOS1) {
            numberMembers = objSOS1->numberMembers();
            members = objSOS1->members();
            type = objSOS1->sosType();
            weights = objSOS1->weights();
          } else {
            numberMembers = objSOS2->numberMembers();
            members = objSOS2->members();
            type = objSOS2->sosType();
            weights = objSOS2->weights();
          }
          CoinSosSet info(numberMembers, members, weights, type);
          // info.setSetType(type);
          // memcpy(info.modifiableWeights(),weights,
          //	 numberMembers*sizeof(double));
          setInfo[numberSOS++] = info;
        }
      }
      clpSolver->replaceSetInfo(numberSOS, setInfo);
    }
  }
}

void CbcModel::roundIntVars()
{
  if (bestSolution_) {
    for (int i = 0; i < solver_->getNumCols(); ++i) {
      if (solver_->isInteger(i)) {
        bestSolution_[i] = floor(bestSolution_[i] + 0.5);
      }
    }
  } // if user wants to round the best solution
}
/*
  Clean model i.e. make SOS/integer variables exactly at bound if needed
  Only if moreSpecialOptions2_ 32768
  Returns number of variables forced out
  cleanVariables array will be used if exists
*/
int CbcModel::cleanBounds(OsiSolverInterface *solver, char *cleanIn)
{
  int numberBad = 0;
#ifndef ZERO_ODD_TOLERANCE
#define ZERO_ODD_TOLERANCE 1.0e-14
#endif
  OsiClpSolverInterface *osiclp = dynamic_cast< OsiClpSolverInterface * >(solver);
  if (osiclp && osiclp->isProvenOptimal()) {
    int numberColumns = osiclp->getNumCols();
    char *cleanVariables;
    if (!cleanIn) {
      cleanVariables = setupCleanVariables();
    } else {
      cleanVariables = cleanIn;
    }
    // If any small values re-do
    ClpSimplex *clp = osiclp->getModelPtr();
    double *solution = clp->primalColumnSolution();
    const double *columnLower = clp->columnLower();
    const double *columnUpper = clp->columnUpper();
    // #define SHOW_BAD
#ifdef SHOW_BAD
    double sumBadLow = 0.0;
    double sumBadHigh = 0.0;
    double maxBadLow = 0.0;
    double maxBadHigh = 0.0;
#endif
    for (int i = 0; i < numberColumns; i++) {
      if (cleanVariables[i]) {
        if (solution[i] > columnUpper[i] + ZERO_ODD_TOLERANCE) {
          numberBad++;
#ifdef SHOW_BAD
          sumBadHigh += solution[i] - columnUpper[i];
          maxBadHigh = std::max(maxBadHigh, solution[i] - columnUpper[i]);
#endif
        } else if (solution[i] < columnLower[i] - ZERO_ODD_TOLERANCE) {
          numberBad++;
#ifdef SHOW_BAD
          sumBadLow += columnLower[i] - solution[i];
          maxBadLow = std::max(maxBadLow, columnLower[i] - solution[i]);
#endif
        }
      }
    }
    if (numberBad) {
#ifdef SHOW_BAD
      printf("%d small variables low (%g max %g), high (%g max %g)\n",
        numberBad, sumBadLow, maxBadLow, sumBadHigh, maxBadHigh);
#endif
      for (int i = 0; i < numberColumns; i++) {
        if (cleanVariables[i]) {
          if (solution[i] > columnUpper[i] + ZERO_ODD_TOLERANCE) {
            solution[i] = columnUpper[i];
            clp->setColumnStatus(i, ClpSimplex::atUpperBound);
          } else if (solution[i] < columnLower[i] - ZERO_ODD_TOLERANCE) {
            solution[i] = columnLower[i];
            clp->setColumnStatus(i, ClpSimplex::atLowerBound);
          }
        }
      }
      int saveLevel = clp->logLevel();
      clp->setLogLevel(0);
      clp->dual();
      clp->setLogLevel(saveLevel);
    }
    if (!cleanIn)
      delete[] cleanVariables;
  }
  return numberBad;
}
// Sets up cleanVariables array (i.e. ones to be careful about)
char *CbcModel::setupCleanVariables()
{
  OsiClpSolverInterface *osiclp = dynamic_cast< OsiClpSolverInterface * >(solver_);
  int numberColumns = osiclp->getNumCols();
  char *cleanVariables = nullptr;
  if (osiclp) {
    cleanVariables = new char[numberColumns];
    memset(cleanVariables, 0, numberColumns);
    for (int i = 0; i < numberObjects_; i++) {
      const CbcSimpleInteger *intvar = dynamic_cast< const CbcSimpleInteger * >(object_[i]);
      const CbcSOS *sos = dynamic_cast< const CbcSOS * >(object_[i]);
      if (intvar) {
#ifdef CLEAN_INTEGER_VARIABLES
        cleanVariables[intvar->columnNumber()] = 1;
#endif
      } else if (sos) {
        int n = sos->numberMembers();
        const int *members = sos->members();
        for (int j = 0; j < n; j++)
          cleanVariables[members[j]] = 2;
      }
    }
  }
  return cleanVariables;
}
/* Returns postProcessed solution in solver(called from event handler)
   Normally used for integer solution (not really tested otherwise)
   solutionType 1 is best integer so far, 0 is current solution
   (may not be integer) */
const OsiSolverInterface *CbcModel::postProcessedSolver(int solutionType)
{
  CbcModel *model = this;
  CglPreProcess *processPointer = model->preProcess();
  OsiSolverInterface *originalModel = nullptr;
  const double *solution = bestSolution();
  while (processPointer) {
    int numberSolvers = processPointer->numberSolvers();
    OsiSolverInterface *solver = processPointer->presolve(numberSolvers - 1)->presolvedModel();
    if (solutionType) {
      // massage solution
      int numberColumns = solver->getNumCols();
      double *saveLower = CoinCopyOfArray(model->solver()->getColLower(), numberColumns);
      double *saveUpper = CoinCopyOfArray(model->solver()->getColUpper(), numberColumns);
      const double *saveSolution = testSolution_;
      setTestSolution(solution);
      model->solver()->setColLower(solution);
      model->solver()->setColUpper(solution);
      OsiBranchingInformation usefulInfo = model->usefulInformation();
      /*
        Run through the objects and use feasibleRegion() to set variable bounds
        so as to fix the variables specified in the objects at their value in
        this solution. Since the object list contains (at least) one object for
        every integer variable, this has the effect of fixing all integer
        variables.
      */
      for (int i = 0; i < model->numberObjects(); i++)
        model->object(i)->feasibleRegion(solver, &usefulInfo);
      setTestSolution(saveSolution);
      model->solver()->setColLower(saveLower);
      model->solver()->setColUpper(saveUpper);
      delete[] saveLower;
      delete[] saveUpper;
    }
    solver->resolve();
    processPointer->postProcess(*solver, false);
    originalModel = processPointer->originalModel();
    solution = originalModel->getColSolution();
    processPointer = nullptr;
    model = model->parentModel();
    processPointer = model ? model->preProcess() : nullptr;
  }
  return originalModel;
}
// Delete a node and possibly null out currentNode_
void CbcModel::deleteNode(CbcNode *node)
{
  delete node;
  if (node == currentNode_)
    currentNode_ = nullptr;
}
// Check if a solution is really valid e.g. lazy constraints
// Returns true if ok or normal cuts (i.e. no atSolution ones)
bool CbcModel::reallyValid(OsiCuts *existingCuts)
{
  /* The 65536 flag is only an early-out: the loop below already tests
     atSolution() per generator, so with no lazy constraints it does nothing
     either way. Testing the flag is wrong, though, because branchAndBound()
     is what sets it, while a MIPStart is applied -- and screened -- before
     branchAndBound() runs. In that window this function returned true
     unconditionally, so a MIPStart violating a lazy constraint was accepted as
     an incumbent without ever being shown to the generator that forbids it;
     the cutoff it then installed excluded the genuine optimum and the search
     reported the model infeasible. Ask the generators directly instead. */
  bool anyAtSolution = false;
  for (int i = 0; i < numberCutGenerators_; i++) {
    if (generator_[i]->atSolution()) {
      anyAtSolution = true;
      break;
    }
  }
  if (!anyAtSolution)
    return true;
  // Solvers that add cuts at solutions (OsiBabSolver type 3, e.g. Bonmin's
  // OA algorithms) handle their atSolution generators themselves, and those
  // generators add rows to the LP directly, so don't run them here (see the
  // lazy constraint test in branchAndBound()). Use the solver's own
  // OsiBabSolver, as this can be called before branchAndBound() has set
  // solverCharacteristics_.
  OsiBabSolver *babSolver = dynamic_cast< OsiBabSolver * >(solver_->getAuxiliaryInfo());
  if (babSolver && babSolver->solutionAddsCuts())
    return true;
  /*
    Now step through the cut generators and see if any of them are flagged to
    run when a new solution is discovered. Only global cuts are useful. (The
    solution being evaluated may not correspond to the current location in the
    search tree --- discovered by heuristic, for example.)
  */
  OsiCuts theseCuts;
  int lastNumberCuts = 0;
  for (int i = 0; i < numberCutGenerators_; i++) {
    bool generate = generator_[i]->atSolution();
    // skip if not optimal and should be (maybe a cut generator has fixed
    // variables)
    if (generator_[i]->needsOptimalBasis() && !solver_->basisIsAvailable())
      generate = false;
    if (generate) {
      generator_[i]->generateCuts(theseCuts, 1, solver_, nullptr);
      int numberCuts = theseCuts.sizeRowCuts();
      const double *solution = solver_->getColSolution();
      double integerTolerance = getDblParam(CbcIntegerTolerance);
      for (int j = lastNumberCuts; j < numberCuts; j++) {
        const OsiRowCut *thisCut = theseCuts.rowCutPtr(j);
        // Check if cut generator is stupid
        if (thisCut->violated(solution) > integerTolerance) {
          if (thisCut->globallyValid()) {
#ifdef CHECK_KNOWN_SOLUTION
            if ((specialOptions_ & 1) != 0) {
              /* As these are global cuts -
                 a) Always get debugger object
                 b) Not fatal error to cutoff optimal (if we have just got
                 optimal)
              */
              const OsiRowCutDebugger *debugger = solver_->getRowCutDebuggerAlways();
              if (debugger) {
                if (debugger->invalidCut(*thisCut))
                  printf("ZZZZ Global cut - cuts off optimal solution!\n");
              }
            }
#endif
            // add to global list
            OsiRowCut newCut(*thisCut);
            newCut.setGloballyValid(true);
            newCut.mutableRow().setTestForDuplicateIndex(false);
            globalCuts_.addCutIfNotDuplicate(newCut);
            generator_[i]->incrementNumberCutsInTotal();
            // and to existing cuts
            if (existingCuts)
              existingCuts->insertIfNotDuplicate(newCut);
          }
        }
      }
    }
  }
  int numberCuts = theseCuts.sizeColCuts();
  for (int i = 0; i < numberCuts; i++) {
    const OsiColCut *thisCut = theseCuts.colCutPtr(i);
    if (thisCut->globallyValid()) {
      // fix
      makeGlobalCut(thisCut);
    }
  }
  return (theseCuts.sizeRowCuts() == 0 && theseCuts.sizeColCuts() == 0);
}

void CbcModel::setRoundIntegerVariables(bool round_)
{
  this->roundIntVars_ = round_;
}

#include "CglFlowCover.hpp"
#include "CglMixedIntegerRounding2.hpp"
#include "CglTwomir.hpp"
#include "CglZeroHalf.hpp"
// later #include "CbcHeuristicDiveCoefficient.hpp"
#include "CbcHeuristicFPump.hpp"
#include "CbcHeuristicRINS.hpp"
int clpBranchAndCut(CbcModel *cbcModel, ClpSimplex *clpModel,
  unsigned int options)
{
  OsiClpSolverInterface *solver = new OsiClpSolverInterface(clpModel);
  int returnCode = clpBranchAndCut(cbcModel, solver, options);
  return returnCode;
}
/*
   A terse way of doing common types of solves.
   Set any extra options in cbcModel e.g. maximum nodes.
   cbcModel should not have any solver - but can have cut generators and heuristics
   options -
   0 2 bit cuts - 0 off, 1 normal, 2, 3
   2 2 heuristics - 0 off, 1 normal, 2, 3
   4 2 preprocessing - 0 off, 1 very lightweight, 2 normal, 3
   6 2 solution in if 1
   return code ?
 */
int clpBranchAndCut(CbcModel *cbcModel, OsiClpSolverInterface *solver,
  unsigned int options)
{
  unsigned char choose[20];
  unsigned char cutOptions = options & 3;
  // 1 - add at root, 2 add, 3 add only if 3
#define CLP_CUT_GENERATORS 8
  unsigned char addCutGenerator[CLP_CUT_GENERATORS] = {
    2, // Probing
    1, // Gomory
    1, // Knapsack
    1, // Clique
    1, // MixedIntegerRounding
    1, // FlowCover
    1, // TwoMirCuts
    1 // ZeroHalf
  };
#define CLP_HEURISTIC_GENERATORS 3
  unsigned char addHeuristicGenerator[CLP_HEURISTIC_GENERATORS] = {
    1, // FeasibilityPump
    1, // Rounding
    1, // RINS
  };
  int heuristicOptions = (options >> 2) & 3;
  int preprocessOptions = (options >> 4) & 3;
  int otherStuff = (options >> 6) & 3;
  double *goodSolution = nullptr;
  if (otherStuff) {
    // save solution
    int numberColumns = solver->getNumCols();
    goodSolution = CoinCopyOfArray(solver->getColSolution(), numberColumns);
  }
  OsiClpSolverInterface *originalSolver = solver;
  CglPreProcess process;
  if (preprocessOptions) {
    switch (preprocessOptions) {
    case 1: {
      solver = dynamic_cast< OsiClpSolverInterface * >(process.preProcessNonDefault(*solver, 0, 1, 99000000));
    } break;
    case 2:
      break;
    case 3:
      break;
    }
  }
  solver->setHintParam(OsiDoReducePrint, true, OsiHintTry);
  solver->resolve();
  OsiSolverInterface *osiSolver = solver->clone();
  cbcModel->assignSolver(osiSolver, false);
  memcpy(choose, addCutGenerator, CLP_CUT_GENERATORS);
  // see what exists
  CglCutGenerator *generator;
  int numberCutGenerators = cbcModel->numberCutGenerators();
  for (int i = 0; i < numberCutGenerators; i++) {
    generator = cbcModel->cutGenerator(i)->generator();
    if (dynamic_cast< CglProbing * >(generator))
      choose[0] = 99;
    if (dynamic_cast< CglGomory * >(generator))
      choose[1] = 99;
    if (dynamic_cast< CglKnapsackCover * >(generator))
      choose[2] = 99;
    if (dynamic_cast< CglClique * >(generator))
      choose[3] = 99;
    if (dynamic_cast< CglMixedIntegerRounding2 * >(generator))
      choose[4] = 99;
    if (dynamic_cast< CglFlowCover * >(generator))
      choose[5] = 99;
    if (dynamic_cast< CglTwomir * >(generator))
      choose[6] = 99;
    if (dynamic_cast< CglZeroHalf * >(generator))
      choose[7] = 99;
  }
  CglProbing probingGen;
  CglGomory gomoryGen;
  CglKnapsackCover knapsackGen;
  CglClique cliqueGen;
  cliqueGen.setStarCliqueReport(false);
  cliqueGen.setRowCliqueReport(false);
  CglMixedIntegerRounding2 mixedGen(1, true, 1);
  CglFlowCover flowGen;
  CglTwomir twomirGen;
  CglZeroHalf zerohalfGen;
  int translate[3] = { 0, -99, -98 };
  if (cutOptions >= choose[0])
    cbcModel->addCutGenerator(&probingGen,
      translate[std::max(choose[0], cutOptions)],
      "Probing");
  if (cutOptions >= choose[1])
    cbcModel->addCutGenerator(&gomoryGen,
      translate[std::max(choose[1], cutOptions)],
      "Gomory");
  if (cutOptions >= choose[2])
    cbcModel->addCutGenerator(&knapsackGen,
      translate[std::max(choose[2], cutOptions)],
      "Knapsack");
  if (cutOptions >= choose[3])
    cbcModel->addCutGenerator(&cliqueGen,
      translate[std::max(choose[3], cutOptions)],
      "Clique");
  if (cutOptions >= choose[4])
    cbcModel->addCutGenerator(&mixedGen,
      translate[std::max(choose[4], cutOptions)],
      "MixedIntegerRounding");
  if (cutOptions >= choose[5])
    cbcModel->addCutGenerator(&flowGen,
      translate[std::max(choose[5], cutOptions)],
      "FlowCover");
  if (cutOptions >= choose[6])
    cbcModel->addCutGenerator(&twomirGen,
      translate[std::max(choose[6], cutOptions)],
      "TwoMir");
  if (cutOptions >= choose[7])
    cbcModel->addCutGenerator(&zerohalfGen,
      translate[std::max(choose[7], cutOptions)],
      "ZeroHalf");
  memcpy(choose, addHeuristicGenerator, CLP_HEURISTIC_GENERATORS);
  // see what exists
  CbcHeuristic *heuristic;
  int numberHeuristics = cbcModel->numberHeuristics();
  for (int i = 0; i < numberHeuristics; i++) {
    heuristic = cbcModel->heuristic(i);
    if (dynamic_cast< CbcHeuristicFPump * >(heuristic))
      choose[0] = 99;
    if (dynamic_cast< CbcRounding * >(heuristic))
      choose[1] = 99;
    if (dynamic_cast< CbcHeuristicRINS * >(heuristic))
      choose[2] = 99;
  }
  switch (heuristicOptions) {
  case 0:
    break;
  case 1:
    if (heuristicOptions >= choose[0]) {
      CbcHeuristicFPump heuristicFPump(*cbcModel);
      heuristicFPump.setWhen(13);
      heuristicFPump.setMaximumPasses(20);
      heuristicFPump.setMaximumRetries(7);
      heuristicFPump.setHeuristicName("feasibility pump");
      heuristicFPump.setInitialWeight(1);
      heuristicFPump.setFractionSmall(0.6);
      cbcModel->addHeuristic(&heuristicFPump);
    }
    if (heuristicOptions >= choose[1]) {
      CbcRounding rounding(*cbcModel);
      rounding.setHeuristicName("rounding");
      cbcModel->addHeuristic(&rounding);
    }
    if (heuristicOptions >= choose[2]) {
      CbcHeuristicRINS heuristicRINS(*cbcModel);
      heuristicRINS.setHeuristicName("RINS");
      heuristicRINS.setFractionSmall(0.5);
      heuristicRINS.setDecayFactor(5.0);
      cbcModel->addHeuristic(&heuristicRINS);
    }
    break;
  case 2:
    abort();
    break;
  case 3:
    abort();
    break;
  }
  if (otherStuff) {
    // set best solution
    if (!preprocessOptions) {
    }
  }
  delete[] goodSolution;
  cbcModel->setPrintFrequency(1000);
  cbcModel->setLogLevel(1);
  cbcModel->branchAndBound();
  if (preprocessOptions) {
    process.postProcess(*cbcModel->solver());
    solver = originalSolver;
  }
  return 0;
}
// Set pointer to output controller
void CbcModel::setBnBOutput(CbcBnBOutput *outputHandler)
{
  if (eventHandler_)
    eventHandler_->setOutputHandler(outputHandler);
}
// Update statistics (after problem restarted)
void CbcModel::updateStatistics(int *strongInfo,int numberStrongIts,
			int maxDepth,int numberDJFixed,
			int numberFathoms,int numberExtraNodes,
			int numberExtraIterations)
{
  for (int i=0;i<3;i++)
    strongInfo_[i]+= strongInfo[i];
  numberStrongIterations_ += numberStrongIts;
  maximumDepthActual_ = std::max(maximumDepthActual_,maxDepth);
  numberDJFixed_ += numberDJFixed;
  numberFathoms_ += numberFathoms;
  numberExtraNodes_ += numberExtraNodes;
  numberExtraIterations_ += numberExtraIterations;
}
#ifdef CBC_MORE_USE_GLOBAL_CUTS
/* Fix variables using two element global cuts */
void CbcModel::fixFromGlobalCuts()
{
  // look at global cuts
  int numberCuts = globalCuts_.sizeRowCuts();
  const double *lower = solver_->getColLower();
  const double *upper = solver_->getColUpper();
#ifdef CHECK_KNOWN_SOLUTION
  const OsiRowCutDebugger *fgcDebugger = nullptr;
  const double *fgcRefSol = nullptr;
  if ((specialOptions_ & 1) != 0) {
    fgcDebugger = solver_->getRowCutDebuggerAlways();
    if (fgcDebugger) {
      fgcRefSol = fgcDebugger->optimalSolution();
      bool fgcOnPath = true;
      for (int k = 0; k < solver_->getNumCols(); k++) {
        if (fgcRefSol[k] < lower[k] - 1.0e-6 || fgcRefSol[k] > upper[k] + 1.0e-6) {
          fgcOnPath = false;
          break;
        }
      }
      if (!fgcOnPath)
        fgcRefSol = nullptr;
    }
  }
#endif
#ifdef CBC_COUNT_FIX
  int nFixed = 0;
#endif
#define DECREASE 0
  for (int i = 0; i < numberCuts; i++) {
    OsiRowCut *COIN_RESTRICT cut = globalCuts_.cut(i);
    if (cut->row().getNumElements() == 2) {
      const int *COIN_RESTRICT column = cut->row().getIndices();
      int col0 = column[0];
      int col1 = column[1];
      if (lower[col0] == upper[col0] && lower[col1] < upper[col1]) {
        const double *COIN_RESTRICT element = cut->row().getElements();
        double lo = cut->lb() - lower[col0] * element[0];
        double up = cut->ub() - lower[col0] * element[0];
        double el1 = element[1];
        double lo1 = lower[col1];
        double up1 = upper[col1];
        if (el1 > 0.0) {
          if (el1 * up1 > up + 1.0e-5) {
            // up1 can be reduced
            up1 = (up + 1.0e-5) / el1;
            if (isInteger(col1))
              up1 = floor(up1 + 1.0e-5);
#if DECREASE == 0
            if (lo1 == up1)
              solver_->setColUpper(col1, up1);
#elif DECREASE > 0
            solver_->setColUpper(col1, up1);
#else
            if (up1 < lo1 + 1.0e-8)
              solver_->setColUpper(col1, up1);
#endif
#ifdef CBC_COUNT_FIX
            if (lo1 == up1)
              nFixed++;
#endif
          }
          if (el1 * lo1 < lo) {
            // lo1 can be increased
            lo1 = (lo - 1.0e-5) / el1;
            if (isInteger(col1))
              lo1 = ceil(lo1 - 1.0e-5);
#if DECREASE == 0
            if (lo1 == up1)
              solver_->setColLower(col1, lo1);
#elif DECREASE > 0
            solver_->setColLower(col1, lo1);
#else
            if (up1 < lo1 + 1.0e-8)
              solver_->setColLower(col1, lo1);
#endif
#ifdef CBC_COUNT_FIX
            if (lo1 == up1)
              nFixed++;
#endif
          }
        } else {
          if (el1 * up1 < lo) {
            // up1 can be reduced
            up1 = (lo - 1.0e-5) / el1;
            if (isInteger(col1))
              up1 = floor(up1 + 1.0e-5);
#if DECREASE == 0
            if (lo1 == up1)
              solver_->setColUpper(col1, up1);
#elif DECREASE > 0
            solver_->setColUpper(col1, up1);
#else
            if (up1 < lo1 + 1.0e-8)
              solver_->setColUpper(col1, up1);
#endif
#ifdef CBC_COUNT_FIX
            if (lo1 == up1)
              nFixed++;
#endif
          }
          if (el1 * lo1 > up) {
            // lo1 can be increased
            lo1 = (up + 1.0e-5) / el1;
            if (isInteger(col1))
              lo1 = ceil(lo1 - 1.0e-5);
#if DECREASE == 0
            if (lo1 == up1)
              solver_->setColLower(col1, lo1);
#elif DECREASE > 0
            solver_->setColLower(col1, lo1);
#else
            if (up1 < lo1 + 1.0e-8)
              solver_->setColLower(col1, lo1);
#endif
#ifdef CBC_COUNT_FIX
            if (lo1 == up1)
              nFixed++;
#endif
          }
        }
      } else if (lower[col0] < upper[col0] && lower[col1] == upper[col1]) {
        const double *COIN_RESTRICT element = cut->row().getElements();
        double lo = cut->lb() - lower[col1] * element[1];
        double up = cut->ub() - lower[col1] * element[1];
        double el0 = element[0];
        double lo0 = lower[col0];
        double up0 = upper[col0];
        if (el0 > 0.0) {
          if (el0 * up0 > up + 1.0e-5) {
            // up0 can be reduced
            up0 = (up + 1.0e-5) / el0;
            if (isInteger(col0))
              up0 = floor(up0 + 1.0e-5);
#if DECREASE == 0
            if (lo0 == up0)
              solver_->setColUpper(col0, up0);
#elif DECREASE > 0
            solver_->setColUpper(col0, up0);
#else
            if (up0 < lo0 + 1.0e-8)
              solver_->setColUpper(col0, up0);
#endif
#ifdef CBC_COUNT_FIX
            if (lo0 == up0)
              nFixed++;
#endif
          }
          if (el0 * lo0 < lo) {
            // lo0 can be increased
            lo0 = (lo - 1.0e-5) / el0;
            if (isInteger(col0))
              lo0 = ceil(lo0 - 1.0e-5);
#if DECREASE == 0
            if (lo0 == up0)
              solver_->setColLower(col0, lo0);
#elif DECREASE > 0
            solver_->setColLower(col0, lo0);
#else
            if (up0 < lo0 + 1.0e-8)
              solver_->setColLower(col0, lo0);
#endif
#ifdef CBC_COUNT_FIX
            if (lo0 == up0)
              nFixed++;
#endif
          }
        } else {
          if (el0 * up0 < lo) {
            // up0 can be reduced
            up0 = (lo - 1.0e-5) / el0;
            if (isInteger(col0))
              up0 = floor(up0 + 1.0e-5);
#if DECREASE == 0
            if (lo0 == up0)
              solver_->setColUpper(col0, up0);
#elif DECREASE > 0
            solver_->setColUpper(col0, up0);
#else
            if (up0 < lo0 + 1.0e-8)
              solver_->setColUpper(col0, up0);
#endif
#ifdef CBC_COUNT_FIX
            if (lo0 == up0)
              nFixed++;
#endif
          }
          if (el0 * lo0 > up) {
            // lo0 can be increased
            lo0 = (up + 0.0e-5) / el0;
            if (isInteger(col0))
              lo0 = ceil(lo0 - 1.0e-5);
#if DECREASE == 0
            if (lo0 == up0)
              solver_->setColLower(col0, lo0);
#elif DECREASE > 0
            solver_->setColLower(col0, lo0);
#else
            if (up0 < lo0 + 1.0e-8)
              solver_->setColLower(col0, lo0);
#endif
#ifdef CBC_COUNT_FIX
            if (lo0 == up0)
              nFixed++;
#endif
          }
        }
      }
    } else {
      break;
    }
  }
#ifdef CHECK_KNOWN_SOLUTION
  if (fgcRefSol) {
    const double *fgcLower = solver_->getColLower();
    const double *fgcUpper = solver_->getColUpper();
    for (int k = 0; k < solver_->getNumCols(); k++) {
      if (fgcRefSol[k] < fgcLower[k] - 1.0e-6 || fgcRefSol[k] > fgcUpper[k] + 1.0e-6) {
        printf("[fixFromGlobalCuts] BAD FIX: col %d (%s) new bounds [%.10g,%.10g] "
               "exclude reference value %.10g\n",
          k, solver_->getColName(k).c_str(), fgcLower[k], fgcUpper[k], fgcRefSol[k]);
      }
    }
  }
#endif
#ifdef CBC_COUNT_FIX
  return nFixed;
#endif
}
#endif

void CbcModel::setProgressCsv(const std::string &fileName, double minRelChange, double heartbeatSeconds)
{
  progressCsv_.reset();
  progressMinChange_ = minRelChange;
  progressHeartbeat_ = heartbeatSeconds > 0.0 ? heartbeatSeconds : COIN_DBL_MAX;
  if (fileName.empty())
    return;
  if (!progressClockOriginSet_)
    startProgressClock();
  FILE *fp = fopen(fileName.c_str(), "w");
  if (!fp) {
    if (standaloneProgress_)
      fprintf(stderr, "Cannot reopen progress CSV '%s'\n", fileName.c_str());
    return;
  }
  fprintf(fp, "time,primal,dual,source,nodes\n");
  progressCsv_.reset(fp, fclose);
  progressInfo_ = CbcProgressInfo();
  // initial state; the dual bound is unknown until the first LP is solved
  fprintf(fp, "0.000,1e+50,-1e+50,start,0\n");
  // These incumbents were accepted before branchAndBound() opened the CSV.
  // Write them as data only: progress callbacks retain their existing B&B-only
  // firing semantics.
  for (const PendingProgressIncumbent &event : preSearchProgress_) {
    fprintf(fp, "%.9f,%.10g,-1e+50,%s,0\n", event.seconds,
      progressTrueObjValue(event.objective), event.source.c_str());
    progressLastNotify_ = event.seconds;
  }
  preSearchProgress_.clear();
  fflush(fp);
}

void CbcModel::shareProgressCsv(CbcModel &owner)
{
  if (!owner.progressMutex_)
    owner.progressMutex_ = std::make_shared< std::mutex >();
  progressCsv_ = owner.progressCsv_;
  progressMutex_ = owner.progressMutex_;
  progressOwner_ = &owner;
}

// Caller holds *progressMutex_ (when there is one). Delivery is serialised and
// always goes through the base model, so handlers need not be thread safe.
double CbcModel::progressTrueObjValue(double value) const
{
  if (standaloneProgress_ && !modelFlipped() && solver_->getObjSense() < 0.0)
    return -value;
  return trueObjValue(value);
}

void CbcModel::publishProgress(const char *source, CbcProgressInfo::Kind kind, bool writeRow,
  bool notifyHandler)
{
  CbcModel *owner = progressOwner_ ? progressOwner_ : this;
  CbcProgressInfo &info = owner->progressInfo_;
  info.seconds = owner->getProgressElapsedSeconds();
  info.primal = owner->progressLastPrimal_ < 1.0e30 ? progressTrueObjValue(owner->progressLastPrimal_) : 1.0e50;
  info.dual = owner->progressDualSeen_ > -1.0e30 ? progressTrueObjValue(owner->progressDualSeen_) : -1.0e50;
  info.nodes = owner->numberNodes_ + owner->numberExtraNodes_;
  info.source = source;
  info.kind = kind;
  owner->progressLastNotify_ = info.seconds;
  if (writeRow && progressCsv_) {
    fprintf(progressCsv_.get(), "%.9f,%.10g,%.10g,%s,%d\n", info.seconds, info.primal, info.dual,
      source, info.nodes);
    fflush(progressCsv_.get());
  }
  if (notifyHandler && owner->eventHandler_ && owner->eventHandler_->event(CbcEventHandler::progress) == CbcEventHandler::stop)
  {
    owner->progressStopRequested_ = true;
    owner->sayEventHappened(); // worker threads notice it through the base model
  }
}

void CbcModel::writeProgressCsv(const char *source)
{
  if (parentModel_ && !progressOwner_)
    return;
  CbcModel *owner = progressOwner_ ? progressOwner_ : this;
  if (!progressCsv_ && !owner->eventHandler_)
    return;
  std::unique_lock< std::mutex > lock;
  if (progressMutex_)
    lock = std::unique_lock< std::mutex >(*progressMutex_);
  // a thread clone may hold a stale cutoff: only report real improvements
  if (progressOwner_) {
    if (bestObjective_ >= owner->progressLastPrimal_)
      return;
    owner->progressLastPrimal_ = bestObjective_;
  } else if (bestObjective_ < progressLastPrimal_) {
    progressLastPrimal_ = bestObjective_;
  }
  publishProgress(source, CbcProgressInfo::incumbent, true);
}

void CbcModel::finishPreSearchProgress()
{
  if ((!progressCsv_ && !eventHandler_) || parentModel_
    || progressInfo_.kind == CbcProgressInfo::final)
    return;
  progressLastPrimal_ = std::min(progressLastPrimal_, bestObjective_);
  if (isProvenOptimal() && bestSolution_)
    progressDualSeen_ = bestObjective_;
  else if (bestPossibleObjective_ > -1.0e30 && bestPossibleObjective_ < 1.0e30)
    progressDualSeen_ = std::max(progressDualSeen_,
      std::min(bestPossibleObjective_, bestObjective_));
  if (eventHandler_)
    eventHandler_->setModel(this);
  publishProgress("final", CbcProgressInfo::final, true, eventHandler_ != nullptr);
}

void CbcModel::reportDualBound(double minObjValue, const char *source)
{
  if (parentModel_ || minObjValue >= 1.0e30 || (!progressCsv_ && !eventHandler_))
    return;
  std::unique_lock< std::mutex > lock;
  if (progressMutex_)
    lock = std::unique_lock< std::mutex >(*progressMutex_);
  minObjValue = std::min(minObjValue, bestObjective_);
  const double scale = std::max(1.0, fabs(minObjValue));
  if (minObjValue > progressDualSeen_)
    progressDualSeen_ = minObjValue;
  bestPossibleObjective_ = std::max(bestPossibleObjective_, minObjValue);
  const bool significant = progressLastDual_ < -1.0e30 || minObjValue >= progressLastDual_ + progressMinChange_ * scale;
  if (significant && minObjValue > progressLastDual_ + 1.0e-9 * scale) {
    progressLastDual_ = minObjValue;
    publishProgress(source, CbcProgressInfo::bound, true);
  } else if (getProgressElapsedSeconds() - progressLastNotify_ >= progressHeartbeat_) {
    publishProgress("tick", CbcProgressInfo::tick, false);
  }
}

void CbcModel::sampleParallelDualBound()
{
  // Without threads, there is no master_ and CbcBaseModel has no children.
#ifdef CBC_THREAD
  if (parentModel_ || !master_ || parallelMode() <= 0 || (!progressCsv_ && !eventHandler_))
    return;
  const double now = getProgressElapsedSeconds();
  if (now - progressLastSample_ < 0.1)
    return;
  progressLastSample_ = now;
  // Only the master dispatches nodes, so none can be between the tree and a
  // worker while it samples; the open nodes plus those being processed bound the optimum.
  lockThread();
  double bound = tree_->getBestPossibleObjective();
  for (int i = 0; i < master_->numberThreads(); i++)
    bound = std::min(bound, master_->child(i)->nodeObjectiveValue());
  unlockThread();
  reportDualBound(bound, "node");
#endif
}

void CbcModel::sampleTreeDualBound()
{
  if (parentModel_ || !tree_ || parallelMode() > 0 || (!progressCsv_ && !eventHandler_))
    return;
  // Called between nodes, where the tree holds every open node (the same point
  // at which the periodic printout refreshes bestPossibleObjective_). Scanning
  // it is linear in the tree size: do it at every node while the tree is
  // small, otherwise at most every 0.1 s.
  const double now = getProgressElapsedSeconds();
  if (tree_->size() >= 1000 && now - progressLastSample_ < 0.1)
    return;
  progressLastSample_ = now;
  reportDualBound(tree_->getBestPossibleObjective(), "node");
}
