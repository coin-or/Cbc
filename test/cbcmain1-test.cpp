/*
 * cbcmain1-test — checks what CbcMain1() leaves in the caller's CbcModel.
 *
 * CbcMain1() solves inside a CbcSolver that has its own copy of the
 * caller's model, and then copies the results back. Before CbcSolver,
 * CbcMain1() worked on the caller's model itself and ended with moveInfo()
 * from the branch-and-bound model, so programs that call CbcMain1() (OS,
 * for example) query the caller's model afterwards: isNodeLimitReached()
 * and isSolutionLimitReached(), which compare the node and solution counts
 * with the limits set by -maxNodes and -maxSolutions, getSolutionCount(),
 * getBestPossibleObjValue() and the other parameters set on the command
 * line. The copy-back used to leave these out, so after -maxNodes,
 * isNodeLimitReached() was false (the caller's model still had no node
 * limit), the solution count was 0, and the best possible objective was
 * the incumbent's objective.
 *
 * The fixture is a multidimensional knapsack (40 binaries, 3 rows, fixed
 * pseudo-random data) that takes many nodes with preprocessing, cuts and
 * heuristics off, so both limits stop the search before it is complete.
 *
 * It also checks that the LP commands (-initialSolve, -dualSimplex,
 * -primalSimplex, and -solve on an LP) report two small unbounded LPs as
 * unbounded rather than optimal, and that the heuristic keywords Rens 'dj',
 * 'djbefore' and 'usesolution' and DINS/RINS 'often' solve the knapsack.
 *
 * Usage: cbcmain1-test
 * Exit code: 0 = all checks passed, 1 = one or more checks failed.
 */

#include "CbcCompareDefault.hpp"
#include "CbcEventHandler.hpp"
#include "CbcFullNodeInfo.hpp"
#include "CbcGeneralDepth.hpp"
#include "CbcHeuristicRENS.hpp"
#include "CbcModel.hpp"
#include "CbcSolver.hpp"
#include "CbcSolverHeuristics.hpp"
#include "ClpFactorization.hpp"
#include "CoinPackedMatrix.hpp"
#include "CglKnapsackCover.hpp"
#include "OsiClpSolverInterface.hpp"
#include "OsiCuts.hpp"

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <string>
#include <vector>

namespace {

int g_failures = 0;

struct RowAddCounts {
  int single = 0;
  int batches = 0;
  int batchRows = 0;
};

class CountingOsiClp : public OsiClpSolverInterface {
public:
  explicit CountingOsiClp(RowAddCounts &counts) : counts_(&counts) {}
  OsiSolverInterface *clone(bool copyData = true) const override
  {
    return copyData ? new CountingOsiClp(*this) : new CountingOsiClp(*counts_);
  }
  using OsiClpSolverInterface::addRow;
  using OsiClpSolverInterface::addRows;
  void addRow(const CoinPackedVectorBase &row, double lower, double upper) override
  {
    ++counts_->single;
    OsiClpSolverInterface::addRow(row, lower, upper);
  }
  void addRows(int count, const CoinPackedVectorBase *const *rows,
    const double *lower, const double *upper) override
  {
    ++counts_->batches;
    counts_->batchRows += count;
    OsiClpSolverInterface::addRows(count, rows, lower, upper);
  }

private:
  RowAddCounts *counts_;
};

void check(bool cond, const std::string &msg)
{
  if (!cond) {
    ++g_failures;
    printf("  FAIL: %s\n", msg.c_str());
  } else {
    printf("  ok:   %s\n", msg.c_str());
  }
  // keep the results in the log if a later solve crashes
  fflush(stdout);
}

/* max sum p_j x_j s.t. sum w_ij x_j <= c_i (i = 0, 1, 2), x binary */
void loadKnapsack(OsiClpSolverInterface &solver)
{
  const int numberColumns = 40;
  const int numberRows = 3;
  unsigned int seed = 12345;
  std::vector< double > profit(numberColumns);
  std::vector< double > capacity(numberRows, 0.0);
  CoinPackedMatrix matrix(false, 0, 0);
  matrix.setDimensions(0, numberColumns);
  for (int j = 0; j < numberColumns; j++) {
    seed = 1103515245u * seed + 12345u;
    profit[j] = 10 + (seed >> 16) % 51;
  }
  for (int i = 0; i < numberRows; i++) {
    std::vector< int > index(numberColumns);
    std::vector< double > weight(numberColumns);
    for (int j = 0; j < numberColumns; j++) {
      seed = 1103515245u * seed + 12345u;
      index[j] = j;
      weight[j] = 10 + (seed >> 16) % 51;
      capacity[i] += weight[j];
    }
    capacity[i] = floor(capacity[i] / 2);
    matrix.appendRow(numberColumns, &index[0], &weight[0]);
  }
  std::vector< double > columnLower(numberColumns, 0.0);
  std::vector< double > columnUpper(numberColumns, 1.0);
  std::vector< double > rowLower(numberRows, -COIN_DBL_MAX);
  solver.loadProblem(matrix, &columnLower[0], &columnUpper[0], &profit[0],
    &rowLower[0], &capacity[0]);
  for (int j = 0; j < numberColumns; j++)
    solver.setInteger(j);
  solver.setObjSense(-1.0);
  solver.messageHandler()->setLogLevel(0);
}

/* Solves the knapsack with CbcMain1() and the given options, which come
 * before -solve, and returns the caller's model through model. */
void solve(CbcModel &model, const std::vector< std::string > &options)
{
  CbcParameters parameters;
  CbcMain0(model, parameters);
  std::vector< const char * > argv;
  argv.push_back("cbcmain1-test");
  argv.push_back("-log=0");
  for (size_t i = 0; i < options.size(); i++)
    argv.push_back(options[i].c_str());
  argv.push_back("-solve");
  argv.push_back("-quit");
  CbcMain1(static_cast< int >(argv.size()), &argv[0], model, parameters);
}

const char *const searchOff[] = { "-preprocess=off", "-cutsOnOff=off",
  "-heuristicsOnOff=off" };

std::vector< std::string > optionsWith(const char *option)
{
  std::vector< std::string > options(searchOff, searchOff + 3);
  options.push_back(option);
  return options;
}

void testNodeLimit()
{
  printf("node limit (-maxNodes=1):\n");
  OsiClpSolverInterface solver;
  loadKnapsack(solver);
  CbcModel model(solver);
  solve(model, optionsWith("-maxNodes=1"));
  check(model.status() == 1 && model.secondaryStatus() == 3,
    "status is stopped on nodes");
  check(model.getMaximumNodes() == 1, "getMaximumNodes() is 1");
  check(model.isNodeLimitReached(), "isNodeLimitReached()");
  check(!model.isSolutionLimitReached(), "!isSolutionLimitReached()");
}

void testSolutionLimit()
{
  printf("solution limit (-maxSolutions=1):\n");
  OsiClpSolverInterface solver;
  loadKnapsack(solver);
  CbcModel model(solver);
  solve(model, optionsWith("-maxSolutions=1"));
  check(model.status() == 1 && model.secondaryStatus() == 6,
    "status is stopped on solutions");
  check(model.getMaximumSolutions() == 1, "getMaximumSolutions() is 1");
  check(model.getSolutionCount() >= 1, "getSolutionCount() >= 1");
  check(model.isSolutionLimitReached(), "isSolutionLimitReached()");
  check(!model.isNodeLimitReached(), "!isNodeLimitReached()");
  check(model.bestSolution() != NULL, "bestSolution() is set");
  // The search is incomplete, so the best possible objective is a bound
  // better than the incumbent's (larger, as the problem is a maximization)
  printf("  objective %g, best possible %g\n", model.getObjValue(),
    model.getBestPossibleObjValue());
  check(model.getBestPossibleObjValue() > model.getObjValue() + 1.0e-6,
    "getBestPossibleObjValue() is a bound better than the incumbent");
}

void testParameters()
{
  printf("parameters (-integerTolerance=1e-5 -allowableGap=0.5):\n");
  OsiClpSolverInterface solver;
  loadKnapsack(solver);
  CbcModel model(solver);
  std::vector< std::string > options;
  options.push_back("-integerTolerance=1e-5");
  options.push_back("-allowableGap=0.5");
  solve(model, options);
  check(model.getIntegerTolerance() == 1.0e-5, "getIntegerTolerance() is 1e-5");
  check(model.getAllowableGap() == 0.5, "getAllowableGap() is 0.5");
}

void testOptimal()
{
  printf("complete search:\n");
  OsiClpSolverInterface solver;
  loadKnapsack(solver);
  CbcModel model(solver);
  solve(model, std::vector< std::string >());
  check(model.isProvenOptimal(), "isProvenOptimal()");
  check(!model.isNodeLimitReached(), "!isNodeLimitReached()");
  check(!model.isSolutionLimitReached(), "!isSolutionLimitReached()");
  check(model.getSolutionCount() >= 1, "getSolutionCount() >= 1");
  check(fabs(model.getBestPossibleObjValue() - model.getObjValue()) <= 1.0e-6,
    "getBestPossibleObjValue() equals the optimal objective");
}

// Cbc #929: interrupt the mini search after solving the node's relaxation.
void testInterruptedMiniSearch(bool scaling)
{
  printf("interrupted mini search (scaling %s):\n", scaling ? "on" : "off");
  OsiClpSolverInterface solver;
  loadKnapsack(solver);
  CbcModel model(solver);
  model.findIntegers(true);
  model.convertToDynamic();
  OsiSolverInterface *node = model.solver();
  node->setHintParam(OsiDoScale, scaling, OsiHintDo);
  node->resolve();
  const double objective = node->getObjValue();
  const int cols = node->getNumCols();
  const int rows = node->getNumRows();
  const std::vector< double > solution(node->getColSolution(), node->getColSolution() + cols);
  const std::vector< double > costs(node->getReducedCost(), node->getReducedCost() + cols);
  const std::vector< double > activity(node->getRowActivity(), node->getRowActivity() + rows);
  const std::vector< double > prices(node->getRowPrice(), node->getRowPrice() + rows);
  const std::vector< double > lower(node->getColLower(), node->getColLower() + cols);
  const std::vector< double > upper(node->getColUpper(), node->getColUpper() + cols);

  // As in branchAndBound(), keep the general depth object just past
  // the ordinary branching objects for chooseClpBranch().
  const int count = model.numberObjects();
  CbcGeneralDepth mini(&model, 2);
  CbcObject *object = &mini;
  model.addObjects(1, &object);
  model.setNumberObjects(count);
  CbcGeneralDepth *search = dynamic_cast< CbcGeneralDepth * >(model.modifiableObject(count));
  search->setPosition(count);

  // Use the original LP. The crunched copy has its own iteration limit.
  ClpSimplex *lp = dynamic_cast< OsiClpSolverInterface * >(node)->getModelPtr();
  lp->factorization()->setGoDenseThreshold(0);
  lp->setMaximumIterations(1);
  CbcNode parent, child;
  int action = child.chooseClpBranch(&model, &parent);
  model.setNumberObjects(count + 1);
  check(search->info()->numberNodesExplored_ > 0, "mini search entered the subtree");
  if (search->info()->nNodes_ < 0) {
    check(action == -1 && !child.branchingObject(), "interrupted mini search requests normal branching");
    check(node->isProvenOptimal() && fabs(node->getObjValue() - objective) < 1.0e-8,
      "normal branching sees the original LP result");
    check(std::equal(solution.begin(), solution.end(), node->getColSolution()), "column solution restored");
    check(std::equal(costs.begin(), costs.end(), node->getReducedCost()), "reduced costs restored");
    check(std::equal(activity.begin(), activity.end(), node->getRowActivity()), "row activities restored");
    check(std::equal(prices.begin(), prices.end(), node->getRowPrice()), "row prices restored");
    check(std::equal(lower.begin(), lower.end(), node->getColLower()), "column lower bounds restored");
    check(std::equal(upper.begin(), upper.end(), node->getColUpper()), "column upper bounds restored");
  } else {
    printf("  skipped: this Clp does not signal an interrupted mini search\n");
  }
}

void testLegacyNodeOrdering()
{
  CbcCompareDefault depth(-3.0);
  depth.sayThreaded();
  CbcNode nodes[3];
  for (int i = 0; i < 3; ++i) {
    nodes[i].setNodeNumber(i);
    nodes[i].setDepth(i + 1);
    nodes[i].setNumberUnsatisfied(6000 * i);
  }
  check(depth.test(&nodes[0], &nodes[1]) && depth.test(&nodes[1], &nodes[2])
      && depth.test(&nodes[0], &nodes[2]) && !depth.test(&nodes[2], &nodes[0]),
    "depth-first order is transitive across large infeasibility differences");

  OsiClpSolverInterface solver;
  loadKnapsack(solver);
  CbcModel model(solver);
  CbcCompareDefault fewest(-2.0);
  check(fewest.every1000Nodes(&model, 1002) && fewest.getWeight() == -1.0,
    "fewest-first transitions even if the node count skips 1000");
}

void testLegacyDiveSchedule()
{
  class DiveProbe : public CbcCompareDefault {
  public:
    bool diving() const { return startNodeNumber_ >= 0; }
  } compare;
  OsiClpSolverInterface solver;
  loadKnapsack(solver);
  CbcModel model(solver);
  model.tree()->setComparison(compare);
  CbcNode nodes[2];
  for (int i = 0; i < 2; ++i) {
    CbcFullNodeInfo *info = new CbcFullNodeInfo();
    info->setNumberBranchesLeft(1);
    info->setNumberPointingToThis(1);
    info->setNodeNumber(i);
    nodes[i].setNodeInfo(info);
    nodes[i].setObjectiveValue(i);
    model.tree()->push(&nodes[i]);
  }
  model.setNodeCount(1002);
  compare.updateDive(&model);
  check(compare.diving() && !compare.test(model.tree()->top(), model.tree()->top()),
    "skipped entry starts a dive without violating self-comparison");
  model.setNodeCount(2001);
  compare.updateDive(&model);
  check(!compare.diving(), "leaving the window ends the dive");
  model.setNodeCount(5002);
  compare.updateDive(&model);
  check(compare.diving(), "a subsequent window starts another dive");
  model.tree()->setComparison(compare);
  model.setNodeCount(5003);
  compare.updateDive(&model);
  check(!compare.diving(), "an early heap rebuild does not restart the same dive");
  while (!model.tree()->empty())
    model.tree()->pop();
}

void testDirectionalFewest()
{
  class StrategyProbe : public CbcEventHandler {
  public:
    StrategyProbe(int way, bool &observed)
      : way_(way)
      , observed_(observed)
    {
    }
    CbcEventHandler *clone() const { return new StrategyProbe(*this); }
    CbcAction event(CbcEvent event)
    {
      if (event == startUp && !model_->parentModel()) {
        const CbcCompareDefault *compare = dynamic_cast< const CbcCompareDefault * >(model_->nodeComparison());
        observed_ = compare && compare->getWeight() == -2.0 && model_->getPreferredWay() == way_;
      }
      return noAction;
    }

  private:
    int way_;
    bool &observed_;
  };
  for (int way : { 1, -1 }) {
    OsiClpSolverInterface solver;
    loadKnapsack(solver);
    CbcModel model(solver);
    bool observed = false;
    StrategyProbe probe(way, observed);
    model.passInEventHandler(&probe);
    auto options = optionsWith(way > 0 ? "-nodeStrategy=upfewest" : "-nodeStrategy=downfewest");
    options.push_back("-maxNodes=1");
    solve(model, options);
    check(observed, way > 0 ? "upfewest sets both traversal and up direction" : "downfewest sets both traversal and down direction");
  }
}

/* Two small unbounded LPs (found by random testing), both unbounded along
 * x0 -> -infinity:
 *   0: min 3x0 + 2x1 + 2x2  s.t.  -x1 + x2 >= -3, 2x1 + 2x2 <= -4, x0 <= 6,
 *      all variables free;
 *   1: min 3x0 - 2x1 + 2x2  s.t.  -x0 - 2x2 >= 1, 2x1 + 2x2 >= 4, -x2 = -7,
 *      x0, x1 free, x2 >= 0. */
void loadUnboundedLp(OsiClpSolverInterface &solver, int which)
{
  const double inf = COIN_DBL_MAX;
  const double rows[2][3][3] = {
    { { 0.0, -1.0, 1.0 }, { 0.0, 2.0, 2.0 }, { 1.0, 0.0, 0.0 } },
    { { -1.0, 0.0, -2.0 }, { 0.0, 2.0, 2.0 }, { 0.0, 0.0, -1.0 } }
  };
  const double costs[2][3] = { { 3.0, 2.0, 2.0 }, { 3.0, -2.0, 2.0 } };
  const double rowLowers[2][3] = { { -3.0, -inf, -inf }, { 1.0, 4.0, -7.0 } };
  const double rowUppers[2][3] = { { inf, -4.0, 6.0 }, { inf, inf, -7.0 } };
  const double columnLower[2][3] = { { -inf, -inf, -inf }, { -inf, -inf, 0.0 } };
  const double columnUpper[] = { inf, inf, inf };
  CoinPackedMatrix matrix(false, 0, 0);
  matrix.setDimensions(0, 3);
  for (int i = 0; i < 3; i++) {
    int index[3], count = 0;
    double value[3];
    for (int j = 0; j < 3; j++) {
      if (rows[which][i][j]) {
        index[count] = j;
        value[count++] = rows[which][i][j];
      }
    }
    matrix.appendRow(count, index, value);
  }
  solver.loadProblem(matrix, columnLower[which], columnUpper, costs[which],
    rowLowers[which], rowUppers[which]);
  solver.messageHandler()->setLogLevel(0);
}

/* The LP commands must report an unbounded LP as unbounded (status 0,
 * secondary status 7). They used to set Clp's flag for running inside
 * branch and bound (COIN_CBC_USING_CLP), with which the dual simplex method
 * accepts a solution that is feasible only for its artificial bounds, and
 * -initialSolve, -dualSimplex and -solve reported these LPs optimal with an
 * objective of -4e10. */
void testUnboundedLp()
{
  printf("unbounded LPs through the LP commands:\n");
  const char *const commands[] = { "-initialSolve", "-dualSimplex",
    "-primalSimplex", "-solve" };
  for (int which = 0; which < 2; which++) {
    for (const char *command : commands) {
      OsiClpSolverInterface solver;
      loadUnboundedLp(solver, which);
      CbcModel model(solver);
      CbcParameters parameters;
      CbcMain0(model, parameters);
      const char *argv[] = { "cbcmain1-test", "-log=0", command, "-quit" };
      CbcMain1(4, argv, model, parameters);
      char text[120];
      sprintf(text, "LP %d, %s: unbounded (status %d, secondary %d)", which,
        command, model.status(), model.secondaryStatus());
      check(model.status() == 0 && model.secondaryStatus() == 7, text);
    }
  }
}

void testPreRootBatch()
{
  for (int testCase = 0; testCase < 5; ++testCase) {
    const bool withCuts = testCase != 0;
    const bool shouldAdd = testCase == 2;
    RowAddCounts counts;
    CountingOsiClp si(counts);
    CoinPackedMatrix matrix(false, 0, 0);
    matrix.setDimensions(0, 6);
    int first[] = { 0, 1, 2 }, second[] = { 3, 4, 5 };
    double weights[] = { 6, 6, 5 };
    matrix.appendRow(3, first, weights);
    matrix.appendRow(3, second, weights);
    double lower[] = { 0, 0, 0, 0, 0, 0 }, upper[] = { 1, 1, 1, 1, 1, 1 };
    double objective[] = { 1, 1, 1, 1, 1, 1 };
    double rowLower[] = { -COIN_DBL_MAX, -COIN_DBL_MAX };
    double rowUpper[] = { withCuts ? 10.0 : 17.0, withCuts ? 10.0 : 17.0 };
    si.loadProblem(matrix, lower, upper, objective, rowLower, rowUpper);
    for (int j = 0; j < 6; ++j)
      si.setInteger(j);
    si.setObjSense(-1.0);
    si.messageHandler()->setLogLevel(0);
    CglKnapsackCover generator;
    OsiCuts expected;
    generator.generatePreRootCuts(si, expected);
    check(expected.sizeRowCuts() == (withCuts ? 2 : 0), "fixture generates expected cuts");
    CbcSolver solver(si);
    solver.initialize();
    solver.parameters()[CbcParam::COEFSTRENGTHENING]->setVal("off");
    solver.parameters()[CbcParam::ROWREDUCTIONS]->setVal("off");
    if (testCase == 2 || testCase == 4)
      solver.parameters()[CbcParam::PREROOTKNAPSACKCUTS]->setVal("on");
    else if (testCase == 3)
      solver.parameters()[CbcParam::PREROOTKNAPSACKCUTS]->setVal("off");
    if (testCase == 4)
      solver.model()->setMaximumSeconds(0.0);
    counts = RowAddCounts();
    check(solver.preRootLPStrenghtening(nullptr, true), "pre-root processing succeeds");
    check(counts.single == 0 && counts.batches == (shouldAdd ? 1 : 0)
        && counts.batchRows == (shouldAdd ? expected.sizeRowCuts() : 0),
      "cover cuts are inserted in one batch, or no batch if empty");
    const OsiSolverInterface *result = solver.model()->solver();
    const int added = shouldAdd ? expected.sizeRowCuts() : 0;
    check(result->getNumRows() == 2 + added, "expected cover cuts are inserted");
    if (shouldAdd && result->getNumRows() == 2 + added) {
      const CoinPackedMatrix *rows = result->getMatrixByRow();
      for (int i = 0; i < expected.sizeRowCuts(); ++i) {
        const OsiRowCut &cut = expected.rowCut(i);
        const int row = 2 + i;
        check(rows->getVector(row) == cut.row()
            && result->getRowLower()[row] == cut.lb()
            && result->getRowUpper()[row] == cut.ub(),
          "inserted cut preserves coefficients, bounds, and order");
      }
    }
  }
}

class StandaloneProgressProbe : public CbcEventHandler {
public:
  struct State {
    int incumbents = 0, finals = 0;
    double primal = 1.0e50;
    bool cancel = true;
  };
  explicit StandaloneProgressProbe(State &state) : state_(state) {}
  CbcEventHandler *clone() const { return new StandaloneProgressProbe(*this); }
  CbcAction event(CbcEvent event)
  {
    if (event == progress) {
      const CbcProgressInfo &info = model_->progressInfo();
      if (info.kind == CbcProgressInfo::incumbent) {
        ++state_.incumbents;
        state_.primal = info.primal;
        return state_.cancel ? stop : noAction;
      }
      if (info.kind == CbcProgressInfo::final) {
        ++state_.finals;
        state_.primal = info.primal;
      }
    }
    return noAction;
  }
private:
  State &state_;
};

void testStandaloneSppGrasp()
{
  CoinPackedMatrix matrix(false, 0, 0);
  matrix.setDimensions(0, 3);
  int first[] = { 0, 2 }, second[] = { 1, 2 };
  double elements[] = { 1.0, 1.0 };
  matrix.appendRow(2, first, elements);
  matrix.appendRow(2, second, elements);
  matrix.appendRow(2, first, elements);
  const double lower[] = { 0.0, 0.0, 0.0 }, upper[] = { 1.0, 1.0, 1.0 };
  const double cost[] = { 2.0, 3.0, 1.0 }, rhs[] = { 1.0, 1.0, 1.0 };
  OsiClpSolverInterface si;
  si.loadProblem(matrix, lower, upper, cost, rhs, rhs);
  for (int j = 0; j < 3; ++j)
    si.setInteger(j);
  for (double sense : { 1.0, -1.0 }) {
    si.setObjSense(sense);
    CbcSolver monitored(si);
    monitored.initialize();
    monitored.model()->messageHandler()->setLogLevel(0);
    StandaloneProgressProbe::State state;
    StandaloneProgressProbe probe(state);
    monitored.model()->passInEventHandler(&probe);
    monitored.parameters()[CbcParam::SPPGRASPITERATIONS]->setVal(0);
    check(monitored.runSppGrasp() == 1 && monitored.hasSolution(),
      "C++ progress callback cancellation retains the incumbent");
    check(state.incumbents == 1 && state.finals == 1
        && fabs(state.primal - monitored.objectiveValue()) < 1e-8
        && monitored.model()->secondaryStatus() == 5,
      "C++ standalone progress reports the saved result and user stop");
    if (monitored.hasSolution()) {
      for (int j = 0; j < monitored.numCols(); ++j) {
        if (monitored.bestSolution()[j] == 0.0) {
          monitored.model()->solver()->setColUpper(j, 0.0);
          break;
        }
      }
      state.cancel = false;
      state.incumbents = state.finals = 0;
      std::deque< std::string > commands = { "-log=0", "-sec=0", "-solve", "-quit" };
      monitored.run(commands);
      check(state.finals == 1 && monitored.hasSolution()
          && fabs(state.primal - monitored.objectiveValue()) < 1e-8,
        "edited model discards old history but reports its own final callback");
    }
  }
  si.setObjSense(1.0);
  CbcSolver solver(si);
  solver.initialize();
  solver.model()->messageHandler()->setLogLevel(0);
  solver.parameters()[CbcParam::BOUNDPROPLEVEL]->setVal("off");
  solver.parameters()[CbcParam::SINGLETONBOUNDS]->setVal("off");
  solver.parameters()[CbcParam::CLQSTRENGTHENING]->setVal("off");
  solver.parameters()[CbcParam::COEFSTRENGTHENING]->setVal("off");
  solver.parameters()[CbcParam::SPPGRASPITERATIONS]->setVal(0);
  check(solver.strengthenModel() == 0 && solver.model()->solver()->getNumRows() == 2,
    "standalone strengthening removes duplicate rows");
  check(!solver.model()->solver()->isProvenOptimal(), "strengthening does not solve the LP");
  check(solver.runSppGrasp() == 1 && solver.hasSolution(),
    "standalone SppGrasp installs an incumbent");
  check(!solver.model()->solver()->isProvenOptimal(), "SppGrasp does not solve the LP");
  if (solver.hasSolution()) {
    const double *x = solver.bestSolution();
    check(fabs(x[0] + x[2] - 1.0) < 1e-8 && fabs(x[1] + x[2] - 1.0) < 1e-8,
      "standalone incumbent satisfies the original rows");
    const double objective = solver.objectiveValue();
    std::deque< std::string > commands = { "-log=0", "-sec=0", "-solve", "-quit" };
    solver.run(commands);
    check(solver.hasSolution() && fabs(solver.objectiveValue() - objective) < 1e-7,
      "a subsequent time-limited solve retains the standalone incumbent");
  }
  si.setObjSense(-1.0);
  si.setDblParam(OsiObjOffset, 7.0);
  CbcSolver maximize(si);
  maximize.initialize();
  maximize.model()->messageHandler()->setLogLevel(0);
  maximize.parameters()[CbcParam::SPPGRASPITERATIONS]->setVal(0);
  check(maximize.runSppGrasp() == 1, "standalone SppGrasp supports maximization");
  if (maximize.hasSolution()) {
    const double *x = maximize.bestSolution();
    const double expected = 2.0 * x[0] + 3.0 * x[1] + x[2] - 7.0;
    check(fabs(maximize.objectiveValue() - expected) < 1e-8,
      "maximization incumbent includes the objective offset");
    check(maximize.runSppGrasp() == 0 && maximize.hasSolution(),
      "a repeated call retains a non-improved incumbent");
    OsiSolverInterface *changed = maximize.model()->solver();
    changed->setObjCoeff(0, 7.0);
    check(maximize.strengthenModel() == 0 && !maximize.hasSolution(),
      "strengthening discards a stale incumbent after objective edits");
    check(maximize.runSppGrasp() == 1, "SppGrasp can find a new incumbent after edits");
    for (int j = 0; j < changed->getNumCols(); ++j)
      changed->setColUpper(j, 0.0);
    maximize.parameters()[CbcParam::TIMELIMIT]->setVal(0.0);
    check(maximize.runSppGrasp() == 0 && !maximize.hasSolution(),
      "an incumbent invalidated by model edits is discarded");
  }

  CbcSolver changedColumns(si);
  changedColumns.initialize();
  changedColumns.model()->messageHandler()->setLogLevel(0);
  changedColumns.parameters()[CbcParam::SPPGRASPITERATIONS]->setVal(0);
  check(changedColumns.runSppGrasp() == 1, "SppGrasp finds an incumbent before adding a column");
  CoinPackedVector empty;
  changedColumns.model()->solver()->addCol(empty, 0.0, 1.0, 0.0);
  changedColumns.parameters()[CbcParam::TIMELIMIT]->setVal(0.0);
  check(changedColumns.runSppGrasp() == 0 && !changedColumns.hasSolution(),
    "a changed column count discards the old incumbent safely");

  CbcSolver editedForSolve(si);
  editedForSolve.initialize();
  editedForSolve.model()->messageHandler()->setLogLevel(0);
  editedForSolve.parameters()[CbcParam::SPPGRASPITERATIONS]->setVal(0);
  check(editedForSolve.runSppGrasp() == 1, "SppGrasp finds an incumbent before a model edit");
  for (int j = 0; j < editedForSolve.numCols(); ++j)
    editedForSolve.model()->solver()->setColUpper(j, 0.0);
  std::deque< std::string > commands = { "-log=0", "-sec=0", "-solve", "-quit" };
  editedForSolve.run(commands);
  check(!editedForSolve.hasSolution(), "a subsequent solve discards an invalidated incumbent");
}

/* The keywords of -rens, -dins and -rins that select more than a pass.
 * Rens 'djbefore', in the tree, and 'dj', in the -doHeuristic pass, used to
 * give plain RENS the node count -1 (2.10's table). smallBranchAndBound()
 * reads a negative count as the restart's "the first numberNodes_ rows are
 * the original ones", and with numberNodes_ = -1 it wrote outside its
 * row-type array (vpm2 and p0548 crashed). doHeuristics() type 1 only adds
 * the tree heuristics, so their node counts can be checked directly. Then
 * the knapsack is solved with each keyword. */
void testHeuristicKeywords()
{
  printf("heuristic keywords:\n");
  {
    OsiClpSolverInterface solver;
    loadKnapsack(solver);
    CbcModel model(solver);
    CbcParameters parameters;
    CbcMain0(model, parameters);
    parameters[CbcParam::RENS]->setKwdVal("djbefore");
    doHeuristics(&model, 1, parameters, 1, 0);
    int numberRens = 0;
    int numberNegative = 0;
    for (int i = 0; i < model.numberHeuristics(); i++) {
      const CbcHeuristicRENS *rens = dynamic_cast< const CbcHeuristicRENS * >(model.heuristic(i));
      if (rens) {
        numberRens++;
        printf("  %s: %d nodes\n", rens->heuristicName(), rens->numberNodes());
        if (rens->numberNodes() < 0)
          numberNegative++;
      }
    }
    check(numberRens > 0 && !numberNegative,
      "-rens=djbefore: no RENS in the tree has a negative node count");
  }
  double optimum;
  {
    OsiClpSolverInterface solver;
    loadKnapsack(solver);
    CbcModel model(solver);
    solve(model, std::vector< std::string >());
    optimum = model.getObjValue();
  }
  const char *const keywords[][2] = { { "-rens=dj", "-doHeuristic=on" },
    { "-rens=djbefore", "-doHeuristic=on" }, { "-rens=djbefore", NULL },
    { "-rens=usesolution", "-doHeuristic=on" }, { "-dins=often", NULL },
    { "-rins=often", NULL } };
  for (const auto &keyword : keywords) {
    OsiClpSolverInterface solver;
    loadKnapsack(solver);
    CbcModel model(solver);
    std::vector< std::string > options;
    options.push_back("-preprocess=off");
    options.push_back("-heuristicsOnOff=off");
    options.push_back(keyword[0]);
    if (keyword[1])
      options.push_back(keyword[1]);
    solve(model, options);
    std::string text = keyword[0];
    if (keyword[1])
      text += std::string(" ") + keyword[1];
    check(model.isProvenOptimal() && fabs(model.getObjValue() - optimum) <= 1.0e-6,
      text + ": optimal");
  }
}

} // namespace

int main(int argc, char **argv)
{
  if (argc == 7 && std::string(argv[1]) == "--seed-test") {
    OsiClpSolverInterface si;
    si.messageHandler()->setLogLevel(0);
    if (si.readMps(argv[2], ""))
      return 1;
    CbcSolver solver(si);
    solver.initialize();
    solver.model()->messageHandler()->setLogLevel(0);
    solver.parameters()[CbcParam::RANDOMSEED]->setVal(std::atoi(argv[3]));
    if (std::string(argv[6]) == "threaded")
      solver.parameters()[CbcParam::THREADS]->setVal(std::atoi(argv[4]));
    solver.parameters()[CbcParam::SPPGRASPTHREADS]->setVal(std::atoi(argv[4]));
    solver.parameters()[CbcParam::SPPGRASPITERATIONS]->setVal(4);
    solver.parameters()[CbcParam::SPPGRASPWORK]->setVal(1.0);
    solver.parameters()[CbcParam::SPPGRASPTIME]->setVal(30.0);
    if (solver.runSppGrasp() != 1 || !solver.hasSolution())
      return 1;
    printf("seed-objective %.17g\n", solver.objectiveValue());
    return 0;
  }
  if (argc == 2 && std::string(argv[1]) == "--standalone") {
    testStandaloneSppGrasp();
    return g_failures ? 1 : 0;
  }
  if (argc > 1) {
    printf("Usage: %s\nChecks what CbcMain1() leaves in the caller's CbcModel.\n",
      argv[0]);
    return 0;
  }
  testNodeLimit();
  testSolutionLimit();
  testParameters();
  testOptimal();
  testInterruptedMiniSearch(true);
  testInterruptedMiniSearch(false);
  testLegacyNodeOrdering();
  testLegacyDiveSchedule();
  testDirectionalFewest();
  testPreRootBatch();
  testStandaloneSppGrasp();
  testUnboundedLp();
  testHeuristicKeywords();
  if (g_failures) {
    printf("%d check(s) failed\n", g_failures);
    return 1;
  }
  printf("all checks passed\n");
  return 0;
}
