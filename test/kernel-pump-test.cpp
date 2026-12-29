// Copyright (C) 2026, Lucas Assuncao and others
// All Rights Reserved.
// This code is licensed under the terms of the Eclipse Public License (EPL).

// Kernel Pump heuristic (-kernelPump) through the C interface, after the tests
// by Lucas Assuncao in mipster.
//
// Part A: root only, no cuts and no other heuristic, so a solution can only
// come from the Kernel Pump (checked by a control run that must find nothing).
// Every kernel objective must give a feasible solution.
// Part B: default search with the Kernel Pump on must reach the same optimum
// as without it.

#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <string>
#include <vector>

#include "Cbc_C_Interface.h"

struct Row {
  std::vector< int > columns;
  std::vector< double > values;
  char sense;
  double rhs;
};

struct Problem {
  const char *name;
  std::vector< double > objective;
  std::vector< double > upper;
  std::vector< int > integer;
  std::vector< Row > rows;
};

static int numberFailures = 0;

#define CHECK(condition, ...)                  \
  do {                                         \
    if (!(condition)) {                        \
      std::printf("FAIL line %d: ", __LINE__); \
      std::printf(__VA_ARGS__);                \
      std::printf("\n");                       \
      numberFailures++;                        \
    }                                          \
  } while (0)

// Small deterministic generator, the same on every platform.
static int nextRandom(unsigned int &state, int low, int high)
{
  state = state * 1103515245u + 12345u;
  return low + static_cast< int >((state >> 16) % static_cast< unsigned int >(high - low + 1));
}

// Generalized assignment with tight capacities.
static Problem assignmentProblem(int agents, int tasks)
{
  Problem p;
  p.name = "assignment";
  unsigned int state = 42;
  std::vector< int > weight(agents * tasks);
  for (int k = 0; k < agents * tasks; k++) {
    weight[k] = nextRandom(state, 5, 25);
    p.objective.push_back(nextRandom(state, 10, 50));
    p.upper.push_back(1.0);
    p.integer.push_back(1);
  }
  for (int j = 0; j < tasks; j++) {
    Row row;
    row.sense = 'E';
    row.rhs = 1.0;
    for (int i = 0; i < agents; i++) {
      row.columns.push_back(i * tasks + j);
      row.values.push_back(1.0);
    }
    p.rows.push_back(row);
  }
  for (int i = 0; i < agents; i++) {
    Row row;
    row.sense = 'L';
    double total = 0.0;
    for (int j = 0; j < tasks; j++) {
      row.columns.push_back(i * tasks + j);
      row.values.push_back(weight[i * tasks + j]);
      total += weight[i * tasks + j];
    }
    row.rhs = std::floor(0.9 * total / agents);
    p.rows.push_back(row);
  }
  return p;
}

// Fixed charge: binary facilities opening continuous supply.
static Problem fixedChargeProblem(int facilities, int customers)
{
  Problem p;
  p.name = "fixed charge";
  unsigned int state = 7;
  for (int i = 0; i < facilities; i++) {
    p.objective.push_back(nextRandom(state, 100, 200));
    p.upper.push_back(1.0);
    p.integer.push_back(1);
  }
  for (int k = 0; k < facilities * customers; k++) {
    p.objective.push_back(nextRandom(state, 1, 20));
    p.upper.push_back(1.0);
    p.integer.push_back(0);
  }
  for (int j = 0; j < customers; j++) {
    Row row;
    row.sense = 'E';
    row.rhs = 1.0;
    for (int i = 0; i < facilities; i++) {
      row.columns.push_back(facilities + i * customers + j);
      row.values.push_back(1.0);
    }
    p.rows.push_back(row);
  }
  for (int i = 0; i < facilities; i++) {
    Row row;
    row.sense = 'L';
    row.rhs = 0.0;
    for (int j = 0; j < customers; j++) {
      row.columns.push_back(facilities + i * customers + j);
      row.values.push_back(1.0);
    }
    row.columns.push_back(i);
    row.values.push_back(-(customers / 3 + 1));
    p.rows.push_back(row);
  }
  return p;
}

static Cbc_Model *load(const Problem &p)
{
  Cbc_Model *model = Cbc_newModel();
  Cbc_setLogLevel(model, 0);
  for (size_t j = 0; j < p.objective.size(); j++)
    Cbc_addCol(model, "", 0.0, p.upper[j], p.objective[j], static_cast< char >(p.integer[j]), 0, NULL, NULL);
  for (size_t i = 0; i < p.rows.size(); i++) {
    const Row &row = p.rows[i];
    Cbc_addRow(model, "", static_cast< int >(row.columns.size()), row.columns.data(),
      row.values.data(), row.sense, row.rhs);
  }
  return model;
}

static bool isFeasible(const Problem &p, const double *x)
{
  for (size_t j = 0; j < p.objective.size(); j++) {
    if (x[j] < -1.0e-6 || x[j] > p.upper[j] + 1.0e-6)
      return false;
    if (p.integer[j] && std::fabs(x[j] - std::floor(x[j] + 0.5)) > 1.0e-6)
      return false;
  }
  for (size_t i = 0; i < p.rows.size(); i++) {
    const Row &row = p.rows[i];
    double activity = 0.0;
    for (size_t k = 0; k < row.columns.size(); k++)
      activity += row.values[k] * x[row.columns[k]];
    if (activity > row.rhs + 1.0e-6)
      return false;
    if (row.sense == 'E' && activity < row.rhs - 1.0e-6)
      return false;
  }
  return true;
}

static void isolate(Cbc_Model *model)
{
  const char *off[] = { "cuts", "heuristicsOnOff", "feasibilityPump",
    "feasibilityJump", "Vnd" };
  for (size_t i = 0; i < sizeof(off) / sizeof(off[0]); i++)
    Cbc_setParameter(model, off[i], "off");
  Cbc_setMaximumNodes(model, 0);
  Cbc_setMaximumSeconds(model, 60.0);
}

static void testProblem(const Problem &p)
{
  Cbc_Model *model = load(p);
  isolate(model);
  Cbc_solve(model);
  CHECK(Cbc_numberSavedSolutions(model) == 0,
    "%s: control run found a solution, cannot isolate the heuristic", p.name);
  Cbc_deleteModel(model);

  const char *objectives[] = { "original", "minBinaries", "maxBinaries" };
  for (int k = 0; k < 3; k++) {
    model = load(p);
    isolate(model);
    Cbc_setParameter(model, "kernelPump", "on");
    Cbc_setParameter(model, "kernelPumpObjective", objectives[k]);
    Cbc_solve(model);
    CHECK(Cbc_numberSavedSolutions(model) > 0 && Cbc_bestSolution(model),
      "%s, %s: no solution", p.name, objectives[k]);
    if (Cbc_bestSolution(model))
      CHECK(isFeasible(p, Cbc_bestSolution(model)),
        "%s, %s: infeasible solution", p.name, objectives[k]);
    Cbc_deleteModel(model);
  }

  double optimum = 0.0;
  for (int use = 0; use < 2; use++) {
    model = load(p);
    Cbc_setParameter(model, "kernelPump", use ? "on" : "off");
    Cbc_setMaximumSeconds(model, 60.0);
    Cbc_solve(model);
    CHECK(Cbc_isProvenOptimal(model), "%s: not proven optimal (kernelPump %d)", p.name, use);
    if (!use)
      optimum = Cbc_getObjValue(model);
    else
      CHECK(std::fabs(Cbc_getObjValue(model) - optimum) < 1.0e-6,
        "%s: optimum %g with the Kernel Pump, %g without", p.name,
        Cbc_getObjValue(model), optimum);
    if (Cbc_bestSolution(model))
      CHECK(isFeasible(p, Cbc_bestSolution(model)), "%s: infeasible optimum", p.name);
    Cbc_deleteModel(model);
  }
}

// Maximization with an objective constant: the value the heuristic reports
// must be on the right scale, or the search would cut off the optimum.
static void testMaximizationWithConstant()
{
  const char *fileName = "kernel-pump-test.lp";
  FILE *file = std::fopen(fileName, "w");
  CHECK(file, "cannot write %s", fileName);
  if (!file)
    return;
  std::fputs("Maximize\n obj: 10 x1 + 13 x2 + 18 x3 + 31 x4 + 7 x5 + 15 x6 + 100\n"
             "Subject To\n"
             " cap: 11 x1 + 15 x2 + 20 x3 + 35 x4 + 10 x5 + 33 x6 <= 47\n"
             " card: x1 + x2 + x3 + x4 + x5 + x6 <= 3\n"
             "Binaries\n x1 x2 x3 x4 x5 x6\nEnd\n",
    file);
  std::fclose(file);
  Cbc_Model *model = Cbc_newModel();
  Cbc_setLogLevel(model, 0);
  CHECK(Cbc_readLp(model, fileName) == 0, "cannot read %s", fileName);
  Cbc_setParameter(model, "kernelPump", "on");
  Cbc_setParameter(model, "kernelPumpObjective", "original");
  Cbc_solve(model);
  CHECK(Cbc_isProvenOptimal(model), "maximization: not proven optimal");
  const double *x = Cbc_bestSolution(model);
  CHECK(x, "maximization: no solution");
  if (x) {
    const double value = 10 * x[0] + 13 * x[1] + 18 * x[2] + 31 * x[3] + 7 * x[4] + 15 * x[5];
    CHECK(std::fabs(value - 41.0) < 1.0e-6, "maximization: value %g, expected 41", value);
  }
  Cbc_deleteModel(model);
  std::remove(fileName);
}

int main()
{
  testProblem(assignmentProblem(5, 20));
  testProblem(fixedChargeProblem(8, 20));
  testMaximizationWithConstant();
  if (numberFailures) {
    std::printf("kernel-pump-test: %d failure(s)\n", numberFailures);
    return 1;
  }
  std::printf("kernel-pump-test: passed\n");
  return 0;
}
