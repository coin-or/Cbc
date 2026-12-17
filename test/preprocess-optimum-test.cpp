/*
 * preprocess-optimum-test — small models whose optimum Cbc's default
 * preprocessing got wrong.
 *
 * Each model is built in-process, solved through CbcMain1() with the
 * default settings (plus -ratioGap=0 -allowableGap=0) and checked: the
 * search must end proven optimal at the known optimum, and the solution
 * returned in the caller's model must satisfy the rows, the bounds, the
 * integrality and the SOS conditions and have the reported objective.
 *
 * s11 (maximize 3 x1 + 2 x2 + x3 + y1 + y2 + y3 over binaries, optimum 7)
 * has a row, x1 + x2 + x3 <= 2, whose columns are in no other row. The
 * default -tunePreProcess 6|512 turns on an option of the first presolve
 * in CglPreProcess under which CoinUtils' remove_dual_action handles such
 * rows: it raised the cheapest columns until the row's lower bound was met
 * and fixed all the others at their lower bounds, whatever their costs.
 * Here it fixed x1, x2 and x3 at 0, and Cbc reported "optimal" 2. Fixed in
 * CoinUtils by checking the costs (coin-or/CoinUtils#296). The model is
 * also solved as a minimization (costs negated) and with -tunePreProcess
 * 6|512 given explicitly, so the test keeps covering that presolve option
 * if the default changes.
 *
 * sos010row (maximize the sum of eight binaries c0 c1 a1 a2 a3 b1 b2 b3,
 * one row c0 + a1 + b2 <= 2, SOS1 {a1, a2, a3}, optimum 6) hit the same
 * presolve bug with the default settings ("optimal" 4). With
 * -tunePreProcess 6, Clp's tightenBounds in CglPreProcess's pass loop fixed
 * a2 and a3, which are in no row, at 1, and Cbc reported the model
 * infeasible (fixed in Cgl by not calling it when columns are prohibited,
 * coin-or/Cgl#168). The SOS set is passed as a CbcSOS object, as the C
 * interface does.
 *
 * slowfbbt (two continuous columns, three rows, optimum 156/35) is feasible,
 * but the bounds that FBBT derives for it converge slowly: tightening s and c
 * once each leaves 7/8 of the remaining gap. CbcBoundPropagation took that for
 * a proof of infeasibility and the solve was skipped (h-g-s/cbcbox#3). On
 * poscycle (x1 - x0 >= 5 and x0 - x1 >= 5) FBBT never stops by itself; the
 * model must still end up infeasible.
 *
 * Usage: preprocess-optimum-test
 * Exit code: 0 = all checks passed, 1 = one or more checks failed.
 */

#include "CbcBoundPropagation.hpp"
#include "CbcModel.hpp"
#include "CbcSOS.hpp"
#include "CbcSolver.hpp"
#include "CoinPackedMatrix.hpp"
#include "CoinTime.hpp"
#include "OsiClpSolverInterface.hpp"

#include <cmath>
#include <cstdio>
#include <string>
#include <vector>

namespace {

int g_failures = 0;

void check(bool cond, const std::string &msg)
{
  if (!cond) {
    ++g_failures;
    printf("  FAIL: %s\n", msg.c_str());
  } else {
    printf("  ok:   %s\n", msg.c_str());
  }
}

struct Row {
  std::vector< int > index;
  std::vector< double > value;
  double lower;
  double upper;
};

struct Model {
  std::vector< double > cost;
  std::vector< Row > rows;
  double sense; // 1 = minimize, -1 = maximize
  std::vector< int > sos1; // members of one SOS1 set, if not empty
};

Row row(const int *index, const double *value, int n, double lower,
  double upper)
{
  Row r;
  r.index.assign(index, index + n);
  r.value.assign(value, value + n);
  r.lower = lower;
  r.upper = upper;
  return r;
}

/* s11: columns x1 x2 x3 y1 y2 y3 */
Model s11(double sense)
{
  const double inf = COIN_DBL_MAX;
  const double cost[] = { 3, 2, 1, 1, 1, 1 };
  Model m;
  m.sense = sense;
  for (int j = 0; j < 6; j++)
    m.cost.push_back(sense < 0 ? cost[j] : -cost[j]);
  const int r1[] = { 0, 1, 2 }, r2[] = { 3, 4, 5 }, r3[] = { 3, 4 },
            r4[] = { 4, 5 };
  const double ones[] = { 1, 1, 1 }, diff[] = { 1, -1 };
  m.rows.push_back(row(r1, ones, 3, -inf, 2)); // x1 + x2 + x3 <= 2
  m.rows.push_back(row(r2, ones, 3, -inf, 2)); // y1 + y2 + y3 <= 2
  m.rows.push_back(row(r3, diff, 2, 0, inf)); // y1 - y2 >= 0
  m.rows.push_back(row(r4, ones, 2, -inf, 1)); // y2 + y3 <= 1
  return m;
}

/* sos010row: columns c0 c1 a1 a2 a3 b1 b2 b3 */
Model sos010row()
{
  Model m;
  m.sense = -1.0;
  m.cost.assign(8, 1.0);
  const int r[] = { 0, 2, 6 };
  const double ones[] = { 1, 1, 1 };
  m.rows.push_back(row(r, ones, 3, -COIN_DBL_MAX, 2)); // c0 + a1 + b2 <= 2
  const int sos[] = { 2, 3, 4 };
  m.sos1.assign(sos, sos + 3);
  return m;
}

void load(const Model &m, OsiClpSolverInterface &solver)
{
  const int numberColumns = static_cast< int >(m.cost.size());
  CoinPackedMatrix matrix(false, 0, 0);
  matrix.setDimensions(0, numberColumns);
  std::vector< double > rowLower, rowUpper;
  for (size_t i = 0; i < m.rows.size(); i++) {
    const Row &r = m.rows[i];
    matrix.appendRow(static_cast< int >(r.index.size()), &r.index[0],
      &r.value[0]);
    rowLower.push_back(r.lower);
    rowUpper.push_back(r.upper);
  }
  std::vector< double > columnLower(numberColumns, 0.0);
  std::vector< double > columnUpper(numberColumns, 1.0);
  solver.loadProblem(matrix, &columnLower[0], &columnUpper[0], &m.cost[0],
    &rowLower[0], &rowUpper[0]);
  for (int j = 0; j < numberColumns; j++)
    solver.setInteger(j);
  solver.setObjSense(m.sense);
  solver.messageHandler()->setLogLevel(0);
}

/* Solves m with CbcMain1() and the given options and checks the result
 * against the optimum (in the model's own sense). */
void solveAndCheck(const char *name, const Model &m, double optimum,
  const std::vector< std::string > &options)
{
  printf("%s", name);
  for (size_t i = 0; i < options.size(); i++)
    printf(" %s", options[i].c_str());
  printf(":\n");
  OsiClpSolverInterface solver;
  load(m, solver);
  CbcModel model(solver);
  CbcParameters parameters;
  CbcMain0(model, parameters);
  if (!m.sos1.empty()) {
    std::vector< double > weights;
    for (size_t k = 0; k < m.sos1.size(); k++)
      weights.push_back(static_cast< double >(k + 1));
    CbcObject *sos = new CbcSOS(&model, static_cast< int >(m.sos1.size()),
      &m.sos1[0], &weights[0], 0, 1);
    model.addObjects(1, &sos);
    delete sos;
  }
  std::vector< const char * > argv;
  argv.push_back("preprocess-optimum-test");
  argv.push_back("-log=0");
  argv.push_back("-ratioGap=0");
  argv.push_back("-allowableGap=0");
  for (size_t i = 0; i < options.size(); i++)
    argv.push_back(options[i].c_str());
  argv.push_back("-solve");
  argv.push_back("-quit");
  CbcMain1(static_cast< int >(argv.size()), &argv[0], model, parameters);

  check(model.isProvenOptimal(), "proven optimal");
  const int numberColumns = static_cast< int >(m.cost.size());
  const double *x = model.bestSolution();
  check(x != NULL && model.getNumCols() == numberColumns,
    "solution for the original columns");
  if (!x || model.getNumCols() != numberColumns)
    return;
  printf("  objective %g (optimum %g)\n", model.getObjValue(), optimum);
  check(fabs(model.getObjValue() - optimum) <= 1.0e-6,
    "objective is the optimum");
  const double tol = 1.0e-6;
  double objective = 0.0;
  bool bounds = true, integral = true;
  for (int j = 0; j < numberColumns; j++) {
    objective += m.cost[j] * x[j];
    if (x[j] < -tol || x[j] > 1.0 + tol)
      bounds = false;
    if (fabs(x[j] - floor(x[j] + 0.5)) > tol)
      integral = false;
  }
  check(bounds, "solution within the column bounds");
  check(integral, "solution integral");
  bool rows = true;
  for (size_t i = 0; i < m.rows.size(); i++) {
    const Row &r = m.rows[i];
    double activity = 0.0;
    for (size_t k = 0; k < r.index.size(); k++)
      activity += r.value[k] * x[r.index[k]];
    if (activity < r.lower - tol || activity > r.upper + tol)
      rows = false;
  }
  check(rows, "solution satisfies the rows");
  if (!m.sos1.empty()) {
    int nonzero = 0;
    for (size_t k = 0; k < m.sos1.size(); k++)
      if (fabs(x[m.sos1[k]]) > tol)
        nonzero++;
    check(nonzero <= 1, "solution satisfies the SOS1 set");
  }
  check(fabs(objective - optimum) <= 1.0e-6,
    "objective of the returned solution is the optimum");
}

/* Loads m with continuous columns in [0, inf). */
void loadContinuous(const Model &m, OsiClpSolverInterface &solver)
{
  load(m, solver);
  for (int j = 0; j < solver.getNumCols(); j++) {
    solver.setContinuous(j);
    solver.setColUpper(j, COIN_DBL_MAX);
  }
}

/* Runs bound propagation on m, then solves the LP. If feasible is true,
 * propagation must not call m infeasible and the LP must end at the optimum.
 * Otherwise one of the two has to find m infeasible. */
void propagateAndCheck(const char *name, const Model &m, bool feasible,
  double optimum, CbcBoundPropagation::Level level)
{
  printf("%s, bound propagation level %d:\n", name, static_cast< int >(level));
  OsiClpSolverInterface solver;
  loadContinuous(m, solver);
  CbcBoundPropagation propagation;
  const bool propagated = propagation.run(&solver, NULL, 0, level, 100, true,
    60.0, CoinGetTimeOfDay());
  solver.initialSolve();
  if (!feasible) {
    check(!propagated || solver.isProvenPrimalInfeasible(),
      "the model is infeasible");
    return;
  }
  check(propagated, "bound propagation does not claim infeasibility");
  check(solver.isProvenOptimal(), "the LP is optimal");
  check(fabs(solver.getObjValue() - optimum) <= 1.0e-6,
    "objective is the optimum");
}

/* slowfbbt: columns s c */
Model slowfbbt()
{
  const double inf = COIN_DBL_MAX;
  Model m;
  m.sense = 1.0;
  m.cost.push_back(0.04);
  m.cost.push_back(0.4);
  const int both[] = { 0, 1 };
  const double r1[] = { 2.45, 7.2 }, r2[] = { 35, 450 }, r3[] = { 0.35, 0.9 };
  m.rows.push_back(row(both, r1, 2, 100, inf)); // 2.45 s + 7.2 c >= 100
  m.rows.push_back(row(both, r2, 2, 2500, inf)); // 35 s + 450 c >= 2500
  m.rows.push_back(row(both, r3, 2, -inf, 13)); // 0.35 s + 0.9 c <= 13
  return m;
}

/* poscycle: columns x0 x1 */
Model poscycle()
{
  const double inf = COIN_DBL_MAX;
  Model m;
  m.sense = 1.0;
  m.cost.assign(2, 1.0);
  const int both[] = { 0, 1 };
  const double r1[] = { -1, 1 }, r2[] = { 1, -1 };
  m.rows.push_back(row(both, r1, 2, 5, inf)); // x1 - x0 >= 5
  m.rows.push_back(row(both, r2, 2, 5, inf)); // x0 - x1 >= 5
  return m;
}

} // namespace

int main()
{
  const std::vector< std::string > defaults;
  std::vector< std::string > tune6and512(1, "-tunePreProcess=518");
  std::vector< std::string > tune6(1, "-tunePreProcess=6");

  solveAndCheck("s11, maximize", s11(-1.0), 7.0, defaults);
  solveAndCheck("s11, maximize", s11(-1.0), 7.0, tune6and512);
  solveAndCheck("s11, minimize the negated costs", s11(1.0), -7.0, defaults);
  solveAndCheck("sos010row", sos010row(), 6.0, defaults);
  solveAndCheck("sos010row", sos010row(), 6.0, tune6);
  const CbcBoundPropagation::Level levels[] = { CbcBoundPropagation::MILPbt,
    CbcBoundPropagation::Fixpoint };
  for (int i = 0; i < 2; i++) {
    propagateAndCheck("slowfbbt", slowfbbt(), true, 156.0 / 35.0, levels[i]);
    propagateAndCheck("poscycle", poscycle(), false, 0.0, levels[i]);
  }

  if (g_failures) {
    printf("%d check(s) failed\n", g_failures);
    return 1;
  }
  printf("all checks passed\n");
  return 0;
}
