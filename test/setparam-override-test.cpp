// Parameters set by name through the C interface (Cbc_setParam) must override
// the typed defaults (Cbc_setAllowableFractionGap and friends) that Cbc_solve()
// translates into command-queue strings. Both kinds end up in the same queue,
// and the last setting of a parameter wins, so the typed values have to go in
// front of the ones set by name.
// This file is licensed under the Eclipse Public License (EPL).
//
// Minimize -3x - 2y + 100000z
// s.t.     2x + 3y <= 4
//          x, y binary, z fixed at 1
//
// The optimum is x=1, y=0 (99997). The MIP start x=0, y=1 (99998) is within
// the default ratio gap of 1e-4 of the root bound, so with the default gap the
// search stops at the MIP start, and the optimum is only found when the
// ratioGap set by name takes effect.
//
// An LP solve does not run the command parser, so it reads the LP settings set
// by name itself (#512). The second half checks, on the first (cold) solve of
// an LP and on a warm re-solve, the values Clp ends up with.
//
// Usage: setparam-override-test
// Exit code: 0 = all checks passed, 1 = one or more checks failed.

#include "Cbc_C_Interface.h"
#include "ClpSimplex.hpp"
#include "CoinMessageHandler.hpp"
#include "CoinTime.hpp"
#include "OsiClpSolverInterface.hpp"

#include <climits>
#include <cmath>
#include <cstdio>

namespace {

Cbc_Model *buildModel()
{
  Cbc_Model *model = Cbc_newModel();

  CoinBigIndex start[] = { 0, 1, 2, 2 };
  int rowindex[] = { 0, 0 };
  double value[] = { 2, 3 };
  double collb[] = { 0, 0, 1 };
  double colub[] = { 1, 1, 1 };
  double obj[] = { -3, -2, 100000 };
  double rowlb[] = { -INFINITY };
  double rowub[] = { 4 };
  int mscols[] = { 0, 1 };
  double msvalues[] = { 0, 1 };

  Cbc_loadProblem(model, 3, 1, start, rowindex, value, collb, colub, obj,
    rowlb, rowub);
  Cbc_setInteger(model, 0);
  Cbc_setInteger(model, 1);

  Cbc_setParam(model, "preprocess", "off");
  Cbc_setParam(model, "heur", "off");
  Cbc_setMIPStartI(model, 2, mscols, msvalues);
  return model;
}

int check(bool ok, const char *what)
{
  printf("%s: %s\n", ok ? "ok" : "FAILED", what);
  return ok ? 0 : 1;
}

// Control: with the default ratio gap the search stops at the MIP start.
// If this one fails, the model no longer tells the two cases apart.
int checkDefaultGap()
{
  Cbc_Model *model = buildModel();
  Cbc_solve(model);
  double objValue = Cbc_getObjValue(model);
  printf("default gap: objective %.6f\n", objValue);
  int failures = check(fabs(objValue - 99998.0) < 1e-6,
    "default ratio gap stops at the MIP start (99998)");
  Cbc_deleteModel(model);
  return failures;
}

// ratioGap set by name must replace the typed default gap.
int checkNamedGap()
{
  Cbc_Model *model = buildModel();
  Cbc_setParam(model, "ratioGap", "0");
  Cbc_solve(model);
  double objValue = Cbc_getObjValue(model);
  printf("ratioGap 0 by name: objective %.6f\n", objValue);
  int failures = check(Cbc_isProvenOptimal(model) != 0,
    "ratioGap 0 set by name: proven optimal");
  failures += check(fabs(objValue - 99997.0) < 1e-6,
    "ratioGap 0 set by name reaches the optimum (99997)");
  Cbc_deleteModel(model);
  return failures;
}

// Minimize -x - y s.t. x + 2y <= 4, 3x + y <= 6, 0 <= x, y <= 10
Cbc_Model *buildLp()
{
  Cbc_Model *model = Cbc_newModel();

  CoinBigIndex start[] = { 0, 2, 4 };
  int rowindex[] = { 0, 1, 0, 1 };
  double value[] = { 1, 3, 2, 1 };
  double collb[] = { 0, 0 };
  double colub[] = { 10, 10 };
  double obj[] = { -1, -1 };
  double rowlb[] = { -INFINITY, -INFINITY };
  double rowub[] = { 4, 6 };

  Cbc_loadProblem(model, 2, 2, start, rowindex, value, collb, colub, obj,
    rowlb, rowub);
  return model;
}

ClpSimplex *clpOf(Cbc_Model *model)
{
  return static_cast< OsiClpSolverInterface * >(Cbc_getSolverPtr(model))->getModelPtr();
}

// Seconds left until Clp's wall-clock deadline, or -1 for no limit. On the
// first solve CbcSolver sets the deadline and clears it again afterwards, so
// it can only be read back after a warm re-solve.
double wallSecondsLeft(ClpSimplex *clp)
{
  double deadline;
  clp->getDblParam(ClpMaxWallSeconds, deadline);
  return deadline < 0.0 ? -1.0 : deadline - CoinWallclockTime();
}

// Counts the messages Clp prints, so that a test can see its log level act
class CountingHandler : public CoinMessageHandler {
public:
  int printed = 0;
  int print() override
  {
    printed++;
    return 0;
  }
  CoinMessageHandler *clone() const override { return new CountingHandler(*this); }
};

// LP settings set by name must reach Clp, in place of the typed values, on the
// first solve and on a warm re-solve; the typed values are left as they were.
int checkNamedLpSettings()
{
  CountingHandler clpOutput;
  Cbc_Model *model = buildLp();
  clpOf(model)->passInMessageHandler(&clpOutput);
  Cbc_setPrimalTolerance(model, 1e-7);
  Cbc_setParam(model, "primalTolerance", "1e-9");
  Cbc_setParam(model, "dualT", "2e-9");
  Cbc_setParam(model, "maxIterations", "1000");
  Cbc_setParam(model, "seconds", "100");
  Cbc_setParam(model, "logLevel", "0");
  int failures = 0;
  for (int pass = 0; pass < 2; pass++) {
    const char *solve = pass ? "warm re-solve" : "first solve";
    if (pass)
      Cbc_setColUpper(model, 0, 1.5);
    Cbc_solve(model);
    ClpSimplex *clp = clpOf(model);
    printf("%s: objective %g, primal tolerance %g, dual tolerance %g, "
           "iteration limit %d, wall seconds left %g, Clp messages %d\n",
      solve, Cbc_getObjValue(model), clp->primalTolerance(), clp->dualTolerance(),
      clp->maximumIterations(), wallSecondsLeft(clp), clpOutput.printed);
    char what[100];
    snprintf(what, sizeof(what), "%s: proven optimal", solve);
    failures += check(Cbc_isProvenOptimal(model) != 0, what);
    snprintf(what, sizeof(what), "%s: primalTolerance set by name", solve);
    failures += check(clp->primalTolerance() == 1e-9, what);
    snprintf(what, sizeof(what), "%s: dualT set by name", solve);
    failures += check(clp->dualTolerance() == 2e-9, what);
    snprintf(what, sizeof(what), "%s: maxIterations set by name", solve);
    failures += check(clp->maximumIterations() == 1000, what);
    if (pass) {
      failures += check(wallSecondsLeft(clp) > 50.0 && wallSecondsLeft(clp) <= 100.0,
        "warm re-solve: seconds set by name");
    }
    snprintf(what, sizeof(what), "%s: logLevel 0 set by name, Clp prints nothing", solve);
    failures += check(clpOutput.printed == 0, what);
  }
  failures += check(Cbc_getPrimalTolerance(model) == 1e-7,
    "the typed primal tolerance is left as it was set");
  Cbc_deleteModel(model);
  return failures;
}

// A value that is not a number, or is out of range, is ignored, and the typed
// value applies. Cbc.jl unsets a parameter by setting it to such a value.
int checkIgnoredLpSettings()
{
  CountingHandler clpOutput;
  Cbc_Model *model = buildLp();
  clpOf(model)->passInMessageHandler(&clpOutput);
  Cbc_setParam(model, "seconds", "??");
  Cbc_setParam(model, "maxIterations", "InvalidIntValue");
  Cbc_setParam(model, "primalTolerance", "-1");
  Cbc_setParam(model, "logLevel", "x");
  Cbc_solve(model);
  ClpSimplex *clp = clpOf(model);
  printf("ignored values: objective %g, primal tolerance %g, iteration limit %d, "
         "Clp messages %d\n",
    Cbc_getObjValue(model), clp->primalTolerance(), clp->maximumIterations(),
    clpOutput.printed);
  int failures = check(Cbc_isProvenOptimal(model) != 0,
    "LP with ignored values: proven optimal");
  failures += check(fabs(Cbc_getObjValue(model) + 2.8) < 1e-9,
    "LP with ignored values: objective -2.8");
  failures += check(clp->maximumIterations() == INT_MAX,
    "maxIterations InvalidIntValue ignored: no iteration limit");
  failures += check(clp->primalTolerance() == Cbc_getPrimalTolerance(model),
    "primalTolerance -1 ignored: the typed tolerance applies");
  failures += check(clpOutput.printed > 0,
    "logLevel x ignored: Clp prints at the typed log level 1");
  Cbc_setColUpper(model, 0, 1.5);
  Cbc_solve(model);
  printf("ignored values, warm re-solve: wall seconds left %g\n", wallSecondsLeft(clp));
  failures += check(wallSecondsLeft(clp) == -1.0,
    "seconds ?? ignored: no time limit on the warm re-solve");
  Cbc_deleteModel(model);
  return failures;
}

// An action ("solve", "dualSimplex", ...) takes no value. Set by name with
// one, it used to be queued as "-solve=dualSimplex": the command parser
// solved, took dualSimplex for a file to read and solved again (#411). It is
// not stored now; parameters, abbreviations included, still are.
int checkActionValue()
{
  Cbc_Model *model = buildModel();
  Cbc_setParameter(model, "solve", "dualSimplex"); // legacy call: warns only
  int failures = check(Cbc_setParam(model, "dualSimplex", "x") == 1,
    "Clp action dualSimplex with a value rejected");
  failures += check(Cbc_setParam(model, "-solve", "barrier") == 1,
    "action -solve with a value rejected");
  failures += check(Cbc_setParam(model, "dualB", "1e8") == 0,
    "dualB (dualBound abbreviated) with a value stored");
  failures += check(Cbc_setParam(model, "ratioGap", "0") == 0,
    "ratioGap with a value stored");
  char value[64];
  failures += check(Cbc_getParam(model, "solve", value, sizeof(value)) != 0,
    "solve=dualSimplex not stored");
  Cbc_solve(model);
  double objValue = Cbc_getObjValue(model);
  printf("action with a value: objective %.6f\n", objValue);
  failures += check(Cbc_isProvenOptimal(model) != 0 && fabs(objValue - 99997.0) < 1e-6,
    "solve with the action values ignored reaches the optimum (99997)");
  Cbc_deleteModel(model);
  return failures;
}

} // namespace

int main()
{
  int failures = 0;
  failures += checkDefaultGap();
  failures += checkNamedGap();
  failures += checkNamedLpSettings();
  failures += checkIgnoredLpSettings();
  failures += checkActionValue();
  if (failures) {
    printf("setparam-override-test: %d check(s) failed\n", failures);
    return 1;
  }
  printf("setparam-override-test: all checks passed\n");
  return 0;
}
