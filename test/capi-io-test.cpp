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

#include <cmath>
#include <cstdio>
#include <string>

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

} // namespace

int main()
{
  int failures = 0;
  failures += checkEmptyModel();
  failures += checkRoundTrip();
  if (failures) {
    printf("capi-io-test: %d check(s) failed\n", failures);
    return 1;
  }
  printf("capi-io-test: all checks passed\n");
  return 0;
}
