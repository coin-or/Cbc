// SOS sets added with Cbc_addSOS() in several calls must survive the growth
// of the C interface's SOS arrays (#363). The arrays start with room for
// 1024 sets; when a call needs more, both are enlarged. sosType used to be
// reallocated from sosRowStart, so the two arrays ended up in the same block:
// set types and set starts overwrote each other, the old sosType block
// leaked, and Cbc_deleteModel() freed the shared block twice.
// This file is licensed under the Eclipse Public License (EPL).
//
// Model (maximize, all columns binary):
//   set 0:          SOS1 over c0, c1               (objective 1 each)
//   sets 1..1023:   SOS1 over pairs of columns fixed at 0
//   set 1024:       SOS1 over a1, a2, a3           (objective 1 each)
//   set 1025:       SOS2 over b1, b2, b3           (objective 1 each)
//   one row:        c0 + a1 + b2 <= 2
// The row keeps the model from becoming empty in preprocessing (a model with
// no rows left hits a separate abort in the root cut loop). It leaves the
// optimum at 4.
// The first call adds sets 0..1023 and fills the initial capacity; the second
// (set 1024) makes the arrays grow; the third (set 1025) goes into the grown
// arrays. The optimum is 1 + 1 + 2 = 4: one of c0, c1, one of a1..a3, and two
// adjacent b's.
//
// Usage: sos-capi-test
// Exit code: 0 = all checks passed, 1 = one or more checks failed.

#include "Cbc_C_Interface.h"

#include <cmath>
#include <cstdio>
#include <vector>

namespace {

int failures = 0;

void check(bool ok, const char *what)
{
  std::printf("%s: %s\n", ok ? "ok" : "FAILED", what);
  if (!ok)
    failures++;
}

} // namespace

int main()
{
  const int nFixedSets = 1023;
  Cbc_Model *model = Cbc_newModel();
  Cbc_setLogLevel(model, 0);
  Cbc_setObjSense(model, -1.0);

  // columns 0, 1: c0, c1; then 2 * nFixedSets columns fixed at 0; then a1..a3, b1..b3
  char name[32];
  for (int j = 0; j < 2; j++) {
    std::snprintf(name, sizeof(name), "c%d", j);
    Cbc_addCol(model, name, 0.0, 1.0, 1.0, 1, 0, NULL, NULL);
  }
  for (int j = 0; j < 2 * nFixedSets; j++) {
    std::snprintf(name, sizeof(name), "f%d", j);
    Cbc_addCol(model, name, 0.0, 0.0, 1.0, 1, 0, NULL, NULL);
  }
  const int firstA = 2 + 2 * nFixedSets;
  const int firstB = firstA + 3;
  for (int j = 0; j < 3; j++) {
    std::snprintf(name, sizeof(name), "a%d", j + 1);
    Cbc_addCol(model, name, 0.0, 1.0, 1.0, 1, 0, NULL, NULL);
  }
  for (int j = 0; j < 3; j++) {
    std::snprintf(name, sizeof(name), "b%d", j + 1);
    Cbc_addCol(model, name, 0.0, 1.0, 1.0, 1, 0, NULL, NULL);
  }
  {
    int cols[] = { 0, firstA, firstB + 1 };
    double coefs[] = { 1, 1, 1 };
    Cbc_addRow(model, "r", 3, cols, coefs, 'L', 2.0);
  }

  // first call: sets 0..1023, exactly the initial capacity
  {
    const int nRows = 1 + nFixedSets;
    std::vector< int > starts(nRows + 1), cols(2 * nRows);
    std::vector< double > weights(2 * nRows);
    for (int r = 0; r < nRows; r++) {
      starts[r] = 2 * r;
      cols[2 * r] = 2 * r;
      cols[2 * r + 1] = 2 * r + 1;
      weights[2 * r] = 1.0;
      weights[2 * r + 1] = 2.0;
    }
    starts[nRows] = 2 * nRows;
    Cbc_addSOS(model, nRows, starts.data(), cols.data(), weights.data(), 1);
  }
  // second call: set 1024 (SOS1), the arrays grow
  {
    int starts[] = { 0, 3 };
    int cols[] = { firstA, firstA + 1, firstA + 2 };
    double weights[] = { 1.0, 2.0, 3.0 };
    Cbc_addSOS(model, 1, starts, cols, weights, 1);
  }
  // third call: set 1025 (SOS2)
  {
    int starts[] = { 0, 3 };
    int cols[] = { firstB, firstB + 1, firstB + 2 };
    double weights[] = { 1.0, 2.0, 3.0 };
    Cbc_addSOS(model, 1, starts, cols, weights, 2);
  }
  check(Cbc_numberSOS(model) == nFixedSets + 3, "number of SOS sets is 1026");

  Cbc_setParameter(model, "seconds", "60");
  Cbc_solve(model);
  check(Cbc_isProvenOptimal(model) != 0, "proven optimal");
  check(std::fabs(Cbc_getObjValue(model) - 4.0) < 1e-6, "objective 4");
  const double *x = Cbc_getColSolution(model);
  if (x) {
    int nonzeroC = (x[0] > 0.5) + (x[1] > 0.5);
    int nonzeroA = 0, nonzeroB = 0;
    for (int j = 0; j < 3; j++) {
      nonzeroA += x[firstA + j] > 0.5;
      nonzeroB += x[firstB + j] > 0.5;
    }
    check(nonzeroC == 1, "one of c0, c1 (SOS1 set 0)");
    check(nonzeroA == 1, "one of a1..a3 (SOS1 set 1024)");
    check(nonzeroB == 2 && x[firstB + 1] > 0.5, "two adjacent b's (SOS2 set 1025)");
    check(x[0] + x[firstA] + x[firstB + 1] < 2.5, "row c0 + a1 + b2 <= 2");
  } else {
    check(false, "solution available");
  }

  // with the old realloc this freed the same block twice
  Cbc_deleteModel(model);

  if (failures)
    std::printf("%d check(s) failed\n", failures);
  else
    std::printf("all checks passed\n");
  return failures ? 1 : 0;
}
