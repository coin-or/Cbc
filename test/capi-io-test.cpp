// C interface: solving a model with nothing loaded, and reading back a model
// written with Cbc_writeMps.
// This file is licensed under the Eclipse Public License (EPL).
//
// 1. Cbc_solve() and Cbc_solveLinearProgram() on a new model, with no rows,
//    no columns and no matrix, crashed in the LP setup (OsiFeatures reads the
//    row-ordered matrix). They must return an abandoned status instead, and
//    the status queries must still answer.
// 2. Cbc_writeMps(model, "name") writes name.mps, or name.mps.gz with zlib.
//    Cbc_readMps(model, "name") must find that file, as the 2.10 reader did.
//    A name that matches no file must still fail.
//
// Usage: capi-io-test
// Exit code: 0 = all checks passed, 1 = one or more checks failed.

#include "Cbc_C_Interface.h"
#include "OsiClpSolverInterface.hpp"

#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <string>
#ifndef _WIN32
#include <unistd.h>
#endif

namespace {

int check(bool ok, const char *what)
{
  printf("%s: %s\n", ok ? "ok    " : "FAILED", what);
  return ok ? 0 : 1;
}

int checkEmptyModel()
{
  int failures = 0;

  Cbc_Model *model = Cbc_newModel();
  Cbc_setLogLevel(model, 0);
  int status = Cbc_solve(model);
  failures += check(status == 2, "Cbc_solve on an empty model returns 2 (abandoned)");
  failures += check(Cbc_isAbandoned(model) != 0, "  and Cbc_isAbandoned is true");
  failures += check(Cbc_isProvenOptimal(model) == 0, "  and Cbc_isProvenOptimal is false");
  Cbc_deleteModel(model);

  model = Cbc_newModel();
  Cbc_setLogLevel(model, 0);
  status = Cbc_solveLinearProgram(model);
  failures += check(status == -1, "Cbc_solveLinearProgram on an empty model returns -1");
  failures += check(Cbc_isAbandoned(model) != 0, "  and Cbc_isAbandoned is true");
  Cbc_deleteModel(model);

  return failures;
}

// Minimize -x - y  s.t.  x + 2y <= 4,  0 <= x <= 3,  y >= 0 integer:
// optimum x = 3, y = 0 (y = 0.5 is not integer), objective -3.
Cbc_Model *buildModel()
{
  Cbc_Model *model = Cbc_newModel();
  Cbc_setLogLevel(model, 0);
  Cbc_addCol(model, "x", 0.0, 3.0, -1.0, 0, 0, NULL, NULL);
  Cbc_addCol(model, "y", 0.0, 1e30, -1.0, 1, 0, NULL, NULL);
  int cols[] = { 0, 1 };
  double coefs[] = { 1.0, 2.0 };
  Cbc_addRow(model, "r", 2, cols, coefs, 'L', 4.0);
  return model;
}

int checkRoundTrip()
{
  int failures = 0;
  const std::string base = "capi-io-test-model";
  const std::string candidates[] = { base, base + ".mps", base + ".mps.gz", base + ".mps.bz2" };
  for (const std::string &f : candidates)
    remove(f.c_str());

  Cbc_Model *model = buildModel();
  Cbc_writeMps(model, base.c_str());
  Cbc_deleteModel(model);

  model = Cbc_newModel();
  Cbc_setLogLevel(model, 0);
  int status = Cbc_readMps(model, base.c_str());
  failures += check(status == 0, "Cbc_readMps(\"name\") reads the file Cbc_writeMps(\"name\") wrote");
  failures += check(Cbc_getNumCols(model) == 2 && Cbc_getNumRows(model) == 1,
    "  with 2 columns and 1 row");
  if (status == 0) {
    Cbc_setAllowableGap(model, 0.0);
    Cbc_setAllowableFractionGap(model, 0.0);
    Cbc_solve(model);
    failures += check(Cbc_isProvenOptimal(model) != 0
        && fabs(Cbc_getObjValue(model) + 3.0) < 1e-6,
      "  and solves to the optimum -3");
  }
  Cbc_deleteModel(model);

  model = Cbc_newModel();
  Cbc_setLogLevel(model, 0);
  status = Cbc_readMps(model, "capi-io-test-no-such-model");
  failures += check(status != 0, "Cbc_readMps of a missing file still fails");
  Cbc_deleteModel(model);

  for (const std::string &f : candidates)
    remove(f.c_str());
  return failures;
}

int checkStandaloneSppGrasp()
{
  int failures = 0;
  for (int reduce = 0; reduce < 2; ++reduce) {
    Cbc_Model *model = Cbc_newModel();
    Cbc_setLogLevel(model, 0);
    Cbc_addCol(model, "x", 0, 1, 2, 1, 0, NULL, NULL);
    Cbc_addCol(model, "y", 0, 1, 3, 1, 0, NULL, NULL);
    Cbc_addCol(model, "z", 0, 1, 1, 1, 0, NULL, NULL);
    int first[] = { 0, 2 }, second[] = { 1, 2 };
    double values[] = { 1, 1 };
    Cbc_addRow(model, "r0", 2, first, values, 'E', 1);
    Cbc_addRow(model, "r1", 2, second, values, 'E', 1);
    Cbc_addRow(model, "duplicate", 2, first, values, 'E', 1);
    Cbc_setParameter(model, "boundPropLevel", "off");
    Cbc_setParameter(model, "singletonBounds", "off");
    Cbc_setParameter(model, "clqstrengthen", "off");
    Cbc_setParameter(model, "coefStrengthening", "off");
    Cbc_setParameter(model, "rowReductions", reduce ? "on" : "off");
    Cbc_setParameter(model, "sppGraspIterations", "0");
    int rowMap[] = { -2, -2, -2 };
    failures += check(Cbc_strengthenModelWithRowMapping(model, rowMap, 2) == -1
        && Cbc_getNumRows(model) == 3,
      "too-small row map leaves the model unchanged");
    failures += check(Cbc_strengthenModelWithRowMapping(model, rowMap, 3) == 0,
      "C API strengthening succeeds");
    failures += check(Cbc_getNumRows(model) == (reduce ? 2 : 3),
      "C API strengthening honors rowReductions");
    failures += check(rowMap[0] == 0 && rowMap[1] == 1
        && rowMap[2] == (reduce ? -1 : 2),
      "C API row map identifies surviving and deleted rows");
    failures += check(Cbc_runSppGrasp(model) == 1, "C API SppGrasp finds an incumbent");
    const double *x = Cbc_bestSolution(model);
    failures += check(x && fabs(x[0] + x[2] - 1) < 1e-8
        && fabs(x[1] + x[2] - 1) < 1e-8,
      "C API incumbent satisfies the original model");
    failures += check(!Cbc_isProvenOptimal(model) && !Cbc_isProvenInfeasible(model)
        && !Cbc_isInitialSolveProvenOptimal(model),
      "heuristic does not claim an LP or MIP proof");
    const double obj = Cbc_getObjValue(model);
    failures += check(Cbc_runSppGrasp(model) == 0 && Cbc_bestSolution(model)
        && fabs(Cbc_getObjValue(model) - obj) < 1e-8,
      "a repeated heuristic call preserves the existing incumbent");
    Cbc_setMaximumSeconds(model, 5);
    Cbc_solve(model);
    failures += check(Cbc_bestSolution(model) && Cbc_getObjValue(model) <= obj + 1e-7,
      "subsequent C API MIP solve retains or improves the incumbent");
    Cbc_deleteModel(model);
  }
  for (int mode = 0; mode < 4; ++mode) {
    const bool dense = (mode & 1) != 0;
    Cbc_Model *model = Cbc_newModel();
    Cbc_setLogLevel(model, 0);
    Cbc_addCol(model, "x", 0, 1, 2, 1, 0, NULL, NULL);
    Cbc_addCol(model, "y", 0, 1, 3, 1, 0, NULL, NULL);
    Cbc_addCol(model, "z", 0, 1, 1, 1, 0, NULL, NULL);
    int first[] = { 0, 2 }, second[] = { 1, 2 };
    double values[] = { 1, 1 };
    Cbc_addRow(model, "r0", 2, first, values, 'E', 1);
    Cbc_addRow(model, "r1", 2, second, values, 'E', 1);
    const double initial[] = { 0, 0, 1 };
    if (dense) {
      Cbc_setInitialSolution(model, initial);
    } else {
      int column = 2;
      double value = 1;
      Cbc_setMIPStartI(model, 1, &column, &value);
    }
    Cbc_setMaximumSeconds(model, mode < 2 ? 0 : 5);
    Cbc_setParameter(model, "sppGraspIterations", "0");
#ifdef CBC_THREAD
    Cbc_setParameter(model, "threads", mode == 3 ? "3" : "0");
#endif
    failures += check(Cbc_runSppGrasp(model) == 0 && Cbc_bestSolution(model)
        && fabs(Cbc_getObjValue(model) - 1) < 1e-8,
      dense ? "dense initial solution is retained without an LP"
            : "sparse MIP start is retained without an LP");
    if (mode >= 2) {
      Cbc_solve(model);
      failures += check(Cbc_bestSolution(model) && fabs(Cbc_getObjValue(model) - 1) < 1e-8,
        "subsequent solve retains an optimal supplied start");
    }
    Cbc_deleteModel(model);
  }
#ifndef _WIN32
  {
    char path[] = "/tmp/cbc-standalone-options-XXXXXX";
    const int fd = mkstemp(path);
    FILE *options = fd < 0 ? NULL : fdopen(fd, "w");
    failures += check(options != NULL, "create standalone options file");
    if (options) {
      fputs("rowReductions off\nsolve -solu ignored.sol -basisOut ignored.bas -seconds 0\n"
            "solu -log 0\nsolu=ignored-again.sol\n", options);
      fclose(options);
      const char *old = getenv("COIN_CBC_OPTIONS");
      const bool hadOld = old != NULL;
      const std::string oldValue = old ? old : "";
      setenv("COIN_CBC_OPTIONS", path, 1);
      Cbc_Model *model = Cbc_newModel();
      Cbc_setLogLevel(model, 0);
      Cbc_addCol(model, "x", 0, 1, 1, 1, 0, NULL, NULL);
      int column = 0;
      double value = 1;
      Cbc_addRow(model, "r0", 1, &column, &value, 'E', 1);
      Cbc_addRow(model, "r1", 1, &column, &value, 'E', 1);
      Cbc_setParameter(model, "boundPropLevel", "off");
      Cbc_setParameter(model, "singletonBounds", "off");
      Cbc_setParameter(model, "clqstrengthen", "off");
      Cbc_setParameter(model, "coefStrengthening", "off");
      Cbc_setParameter(model, "rowReductions", "on");
      failures += check(Cbc_strengthenModel(model) == 0 && Cbc_getNumRows(model) == 2,
        "options file overrides named standalone settings");
      failures += check(Cbc_runSppGrasp(model) == 0 && !Cbc_isProvenOptimal(model),
        "options file time limit applies without executing its solve action");
      Cbc_deleteModel(model);
      if (hadOld)
        setenv("COIN_CBC_OPTIONS", oldValue.c_str(), 1);
      else
        unsetenv("COIN_CBC_OPTIONS");
      remove(path);
    } else if (fd >= 0) {
      close(fd);
      remove(path);
    }
  }
#endif
  Cbc_Model *limited = Cbc_newModel();
  Cbc_setLogLevel(limited, 0);
  Cbc_addCol(limited, "x", 0, 1, 1, 1, 0, NULL, NULL);
  int x = 0;
  double one = 1;
  Cbc_addRow(limited, "r", 1, &x, &one, 'E', 1);
  Cbc_setMaximumSeconds(limited, 0);
  failures += check(Cbc_runSppGrasp(limited) == 0, "C API heuristic honors zero time limit");
  failures += check(Cbc_bestSolution(limited) == NULL && !Cbc_isProvenInfeasible(limited),
    "no solution does not expose a stale result or claim infeasibility");
  int starts[] = { 0, 1 };
  double weights[] = { 1 };
  Cbc_addSOS(limited, 1, starts, &x, weights, 1);
  failures += check(Cbc_runSppGrasp(limited) == -1, "C API rejects unsupported SOS constraints");
  Cbc_deleteModel(limited);

  Cbc_Model *maximize = Cbc_newModel();
  Cbc_setLogLevel(maximize, 0);
  Cbc_addCol(maximize, "x", 0, 1, 2, 1, 0, NULL, NULL);
  Cbc_addCol(maximize, "y", 0, 1, 1, 1, 0, NULL, NULL);
  int cols[] = { 0, 1 };
  double coefficients[] = { 1, 1 };
  Cbc_addRow(maximize, "r", 2, cols, coefficients, 'E', 1);
  Cbc_setParameter(maximize, "boundPropLevel", "off");
  Cbc_setParameter(maximize, "singletonBounds", "off");
  Cbc_setParameter(maximize, "clqstrengthen", "off");
  Cbc_setParameter(maximize, "coefStrengthening", "off");
  Cbc_setParameter(maximize, "rowReductions", "off");
  failures += check(Cbc_strengthenModel(maximize) == 0, "C API prepares maximization model");
  Cbc_setObjSense(maximize, -1);
  static_cast< OsiClpSolverInterface * >(Cbc_getSolverPtr(maximize))->setDblParam(OsiObjOffset, 4);
  Cbc_setParameter(maximize, "sppGraspIterations", "0");
  failures += check(Cbc_runSppGrasp(maximize) == 1, "C API SppGrasp supports maximization");
  const double *best = Cbc_bestSolution(maximize);
  const double expected = best ? 2 * best[0] + best[1] - 4 : 0;
  double offset = 0;
  static_cast< OsiClpSolverInterface * >(Cbc_getSolverPtr(maximize))->getDblParam(OsiObjOffset, offset);
  if (best && (fabs(Cbc_getObjValue(maximize) - expected) >= 1e-8
      || (Cbc_numberSavedSolutions(maximize) > 0
        && fabs(Cbc_savedSolutionObj(maximize, 0) - expected) >= 1e-8)))
    printf("max objective expected %g, incumbent %g, saved %g, offset %g\n",
      expected, Cbc_getObjValue(maximize), Cbc_savedSolutionObj(maximize, 0), offset);
  failures += check(best && fabs(Cbc_getObjValue(maximize) - expected) < 1e-8
      && Cbc_numberSavedSolutions(maximize) > 0
      && fabs(Cbc_savedSolutionObj(maximize, 0) - expected) < 1e-8,
    "C API incumbent and solution pool use original objective sense and offset");
  Cbc_setObjCoeff(maximize, 0, 7);
  Cbc_setMaximumSeconds(maximize, 0);
  failures += check(Cbc_runSppGrasp(maximize) == 0 && Cbc_bestSolution(maximize)
      && fabs(Cbc_getObjValue(maximize)
          - (7 * Cbc_bestSolution(maximize)[0] + Cbc_bestSolution(maximize)[1] - 4)) < 1e-8,
    "a retained incumbent is re-evaluated after an objective change");
  Cbc_setColUpper(maximize, 0, 0);
  Cbc_setColUpper(maximize, 1, 0);
  failures += check(Cbc_runSppGrasp(maximize) == 0 && !Cbc_bestSolution(maximize)
      && !Cbc_isProvenInfeasible(maximize),
    "an incumbent invalidated by model edits is discarded");
  Cbc_deleteModel(maximize);

  Cbc_Model *invalid = Cbc_newModel();
  Cbc_setParameter(invalid, "sppGraspIterations", "-1");
  failures += check(Cbc_runSppGrasp(invalid) == -1, "C API rejects an invalid heuristic parameter");
  Cbc_deleteModel(invalid);
  return failures;
}

} // namespace

int main(int argc, char **argv)
{
  if (argc == 7 && std::string(argv[1]) == "--seed-test") {
    Cbc_Model *model = Cbc_newModel();
    Cbc_setLogLevel(model, 0);
    if (Cbc_readMps(model, argv[2])) {
      Cbc_deleteModel(model);
      return 1;
    }
    const std::string mode(argv[5]);
    if (mode == "typed" || mode == "clone")
      Cbc_setIntParam(model, INT_PARAM_RANDOM_SEED, std::atoi(argv[3]));
    else if (mode == "override") {
      Cbc_setIntParam(model, INT_PARAM_RANDOM_SEED, 2);
      Cbc_setParameter(model, "randomCbcSeed", argv[3]);
    } else
      Cbc_setParameter(model, "randomCbcSeed", argv[3]);
    if (std::string(argv[6]) == "threaded")
      Cbc_setParameter(model, "threads", argv[4]);
    Cbc_setParameter(model, "sppGraspThreads", argv[4]);
    Cbc_setParameter(model, "sppGraspIterations", "4");
    Cbc_setParameter(model, "sppGraspWork", "1");
    Cbc_setParameter(model, "sppGraspTime", "30");
    if (mode == "clone") {
      Cbc_Model *copy = Cbc_clone(model);
      Cbc_deleteModel(model);
      model = copy;
    }
    const int status = Cbc_runSppGrasp(model);
    if (status == 1 && Cbc_bestSolution(model))
      printf("seed-objective %.17g\n", Cbc_getObjValue(model));
    Cbc_deleteModel(model);
    return status == 1 ? 0 : 1;
  }
  int failures = 0;
  failures += checkEmptyModel();
  failures += checkRoundTrip();
  failures += checkStandaloneSppGrasp();
  if (failures) {
    printf("capi-io-test: %d check(s) failed\n", failures);
    return 1;
  }
  printf("capi-io-test: all checks passed\n");
  return 0;
}
