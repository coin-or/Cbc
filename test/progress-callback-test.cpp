// Search-progress callback (Cbc_setProgressCallback / CbcEventHandler::progress):
// events must be serialised, ordered in time, monotone in both bounds, end with
// exactly one FINAL event that matches the solver's result, and be complete with
// worker threads. Maximisation and minimisation are both covered.
// This file is licensed under the Eclipse Public License (EPL).

#include "Cbc_C_Interface.h"

#include <atomic>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <string>
#include <thread>
#include <vector>

namespace {
struct Monitor {
  Cbc_Model *model = nullptr;
  double sense = 1.0; // +1 minimise, -1 maximise
  std::atomic< int > inside{ 0 };
  int events = 0, incumbents = 0, finals = 0, afterFinal = 0;
  int problems = 0;
  int stopAfter = 0; // ask Cbc to stop once this many events were seen
  // stopping rule evaluated on the event data: 'i' first incumbent, 'g' gap,
  // 'n' nodes, 't' seconds, 'r' root LP event, 'c' cut pass event
  char rule = 0;
  double limit = 0.0;
  int stopEvents = 0; // events after the one that requested the stop
  bool stopped = false;
  int stoppedNodes = 0;
  double lastTime = -1.0;
  double bestPrimal = 1.0e300, bestDual = -1.0e300; // minimisation sign
  double finalPrimal = 0.0, finalDual = 0.0;
  bool finalHasIncumbent = false;
  void bad(const char *what)
  {
    if (problems++ < 5)
      printf("    problem: %s\n", what);
  }
};

int CBC_LINKAGE_CB callback(Cbc_Model *model, const Cbc_ProgressInfo *info, void *data)
{
  Monitor &m = *static_cast< Monitor * >(data);
  if (m.inside.fetch_add(1) != 0)
    m.bad("callbacks overlap");
  // widen the window in which an unserialised second call would be seen
  std::this_thread::sleep_for(std::chrono::microseconds(200));
  m.events++;
  if (model != m.model)
    m.bad("wrong Cbc_Model handle");
  if (info->struct_size != (int)sizeof(Cbc_ProgressInfo))
    m.bad("struct_size");
  if (m.finals)
    m.afterFinal++;
  if (info->seconds < m.lastTime)
    m.bad("time went backwards");
  m.lastTime = info->seconds;
  if (info->has_incumbent) {
    const double p = m.sense * info->primal;
    if (p > m.bestPrimal + 1.0e-6 * (1.0 + fabs(p)))
      m.bad("incumbent got worse");
    m.bestPrimal = std::min(m.bestPrimal, p);
  }
  if (info->has_bound) {
    const double d = m.sense * info->dual;
    if (d < m.bestDual - 1.0e-6 * (1.0 + fabs(d)))
      m.bad("dual bound got worse");
    m.bestDual = std::max(m.bestDual, d);
  }
  if (info->kind == CBC_PROGRESS_INCUMBENT) {
    m.incumbents++;
    if (!info->has_incumbent)
      m.bad("INCUMBENT event without incumbent");
  }
  if (info->gap < 0.0 || info->gap > 1.0 + 1.0e-9)
    m.bad("gap out of [0,1]");
  if (!info->source || !info->source[0])
    m.bad("empty source");
  if (info->kind == CBC_PROGRESS_FINAL) {
    m.finals++;
    m.finalPrimal = info->primal;
    m.finalDual = info->dual;
    m.finalHasIncumbent = info->has_incumbent;
  }
  m.inside.fetch_sub(1);
  if (m.stopped)
    m.stopEvents++;
  if (m.rule && !m.stopped && info->kind != CBC_PROGRESS_FINAL) {
    bool stop = false;
    switch (m.rule) {
    case 'i': stop = info->has_incumbent; break;
    case 'g': stop = info->has_incumbent && info->has_bound && info->gap <= m.limit; break;
    case 'n': stop = info->nodes >= m.limit; break;
    case 't': stop = info->seconds >= m.limit; break;
    case 'r': stop = std::string(info->source) == "rootLP"; break;
    case 'c': stop = std::string(info->source) == "cutpass"; break;
    }
    if (stop) {
      m.stopped = true;
      m.stoppedNodes = info->nodes;
      return 1;
    }
  }
  return m.stopAfter && m.events >= m.stopAfter;
}

// the incumbent callback shares the lock of the progress callback
int CBC_LINKAGE_CB incumbent(void *, double, int, char **, double *, void *data)
{
  Monitor &m = *static_cast< Monitor * >(data);
  if (m.inside.fetch_add(1) != 0)
    m.bad("incumbent and progress callbacks overlap");
  std::this_thread::sleep_for(std::chrono::microseconds(200));
  m.inside.fetch_sub(1);
  return 0;
}

// multi-dimensional 0-1 knapsack, big enough to branch a little
Cbc_Model *build(double sense, int n = 36)
{
  Cbc_Model *model = Cbc_newModel();
  Cbc_setLogLevel(model, 0);
  Cbc_setObjSense(model, sense < 0 ? -1.0 : 1.0);
  const int rows = n > 40 ? 10 : 4;
  unsigned seed = 12345;
  auto next = [&seed]() { seed = seed * 1103515245u + 12345u; return (seed >> 16) & 0x7fff; };
  std::vector< std::vector< double > > a(rows, std::vector< double >(n));
  std::vector< double > rhs(rows, 0.0);
  for (int j = 0; j < n; j++) {
    double obj = 20 + next() % 60;
    double w = 0;
    for (int i = 0; i < rows; i++) {
      a[i][j] = 5 + next() % 40;
      rhs[i] += a[i][j];
      w += a[i][j];
    }
    if (n > 40) // strongly correlated: hard for branch and bound
      obj = w + 10;
    std::string name = "x" + std::to_string(j);
    Cbc_addCol(model, name.c_str(), 0.0, 1.0, sense < 0 ? obj : -obj, 1, 0, nullptr, nullptr);
  }
  std::vector< int > idx(n);
  for (int j = 0; j < n; j++)
    idx[j] = j;
  for (int i = 0; i < rows; i++) {
    std::string name = "r" + std::to_string(i);
    Cbc_addRow(model, name.c_str(), n, idx.data(), a[i].data(), 'L', rhs[i] * 0.35);
  }
  return model;
}

int run(double sense, const char *threads, int stopAfter = 0)
{
  Monitor m;
  m.sense = sense;
  m.stopAfter = stopAfter;
  m.model = build(sense, stopAfter ? 70 : 36);
  Cbc_setParameter(m.model, "threads", threads);
  Cbc_setParameter(m.model, "progressInterval", "0.001");
  Cbc_setParameter(m.model, "progressMinChange", "0");
  Cbc_setProgressCallback(m.model, callback, &m);
  Cbc_addIncCallback(m.model, incumbent, &m);
  Cbc_solve(m.model);
  const bool optimal = Cbc_isProvenOptimal(m.model);
  const double obj = Cbc_getObjValue(m.model);
  if (m.events == 0)
    m.bad("no events");
  if (stopAfter) {
    if (optimal)
      m.bad("search was not stopped by the callback");
    if (m.events > stopAfter + 2 * atoi(threads) + 3)
      m.bad("too many events after the stop request");
  }
  if (m.finals != 1)
    m.bad("expected exactly one FINAL event");
  if (m.afterFinal)
    m.bad("events after FINAL");
  if (!stopAfter && m.incumbents == 0)
    m.bad("no INCUMBENT event");
  if (!stopAfter && (!m.finalHasIncumbent || fabs(m.finalPrimal - obj) > 1.0e-6 * (1.0 + fabs(obj))))
    m.bad("FINAL primal differs from the solver's objective");
  if (!stopAfter && optimal && fabs(m.sense * m.finalDual - m.sense * obj) > 1.0e-6 * (1.0 + fabs(obj)))
    m.bad("FINAL dual differs from the optimum although proven optimal");
  const bool passed = m.problems == 0;
  printf("  %s: sense=%.0f threads=%s events=%d incumbents=%d obj=%.10g optimal=%d\n",
    passed ? "ok" : "FAIL", sense, threads, m.events, m.incumbents, obj, optimal);
  Cbc_deleteModel(m.model);
  return passed ? 0 : 1;
}

// The callback's return value implements an arbitrary stopping rule. The solver
// must report "stopped on user event" (status 1, secondary 5), keep the best
// solution found so far, and deliver exactly one FINAL event.
int runRule(char rule, double limit, const char *threads, double sense = 1.0)
{
  Monitor m;
  m.sense = sense;
  m.rule = rule;
  m.limit = limit;
  m.model = build(sense, 70);
  if (getenv("PROGRESS_TEST_LOG"))
    Cbc_setLogLevel(m.model, 1);
  Cbc_setParameter(m.model, "threads", threads);
  Cbc_setParameter(m.model, "progressInterval", "0.01");
  Cbc_setParameter(m.model, "progressMinChange", "0");
  Cbc_setProgressCallback(m.model, callback, &m);
  Cbc_solve(m.model);
  const int status = Cbc_status(m.model), sec = Cbc_secondaryStatus(m.model);
  const double obj = Cbc_getObjValue(m.model);
  const bool hasSol = Cbc_numberSavedSolutions(m.model) > 0 || Cbc_bestSolution(m.model) != nullptr;
  if (!m.stopped)
    m.bad("the rule never fired");
  if (Cbc_isProvenOptimal(m.model))
    m.bad("reported proven optimal after a user stop");
  if (status != 1 || sec != 5)
    m.bad("status is not 1 / secondary 5");
  if (Cbc_isAbandoned(m.model))
    m.bad("reported abandoned");
  if (m.finals != 1 || m.afterFinal)
    m.bad("FINAL event count");
  if (m.finalHasIncumbent != hasSol)
    m.bad("FINAL incumbent flag differs from the saved solution");
  if (m.finalHasIncumbent && fabs(m.finalPrimal - obj) > 1.0e-6 * (1.0 + fabs(obj)))
    m.bad("FINAL primal differs from the solver's objective");
  if ((rule == 'i' || rule == 'g') && !hasSol)
    m.bad("stopped on an incumbent but no solution was kept");
  if (rule == 'n' && m.stoppedNodes < limit)
    m.bad("stopped before the node limit");
  const bool passed = m.problems == 0;
  printf("  %s: rule=%c limit=%g threads=%s status=%d/%d events=%d nodes@stop=%d obj=%.10g\n",
    passed ? "ok" : "FAIL", rule, limit, threads, status, sec, m.events, m.stoppedNodes, hasSol ? obj : 0.0);
  Cbc_deleteModel(m.model);
  return passed ? 0 : 1;
}

Cbc_Model *buildSpp()
{
  const int rows = 60, columns = 240;
  Cbc_Model *model = Cbc_newModel();
  Cbc_setLogLevel(model, 0);
  for (int j = 0; j < columns; ++j) {
    std::string name = "x" + std::to_string(j);
    Cbc_addCol(model, name.c_str(), 0, 1, j < rows ? 100.0 : 30.0 + j % 19,
      1, 0, nullptr, nullptr);
  }
  for (int i = 0; i < rows; ++i) {
    std::vector< int > indices(1, i);
    for (int j = rows; j < columns; ++j) {
      int start = (j * 17) % rows;
      if ((i - start + rows) % rows < 2 + j % 4)
        indices.push_back(j);
    }
    std::vector< double > values(indices.size(), 1.0);
    std::string name = "r" + std::to_string(i);
    Cbc_addRow(model, name.c_str(), static_cast< int >(indices.size()),
      indices.data(), values.data(), 'E', 1.0);
  }
  return model;
}

int runStandalone(const char *threads, bool stop, double sense = 1.0)
{
  Monitor m;
  m.sense = sense;
  m.model = buildSpp();
  Cbc_setObjSense(m.model, sense);
  m.rule = stop ? 'i' : 0;
  Cbc_setParameter(m.model, "threads", threads);
  Cbc_setParameter(m.model, "sppGraspThreads", threads);
  Cbc_setParameter(m.model, "sppGraspIterations", "2000");
  Cbc_setParameter(m.model, "sppGraspWork", "5");
  Cbc_setParameter(m.model, "progressInterval", "0.001");
  Cbc_setProgressCallback(m.model, callback, &m);
  Cbc_setParameter(m.model, "boundPropLevel", "off");
  Cbc_setParameter(m.model, "singletonBounds", "off");
  Cbc_setParameter(m.model, "clqstrengthen", "off");
  Cbc_setParameter(m.model, "coefStrengthening", "off");
  Cbc_setParameter(m.model, "rowReductions", "off");
  if (Cbc_strengthenModel(m.model) != 0)
    m.bad("standalone strengthening failed");
  std::this_thread::sleep_for(std::chrono::milliseconds(30));
  const int result = Cbc_runSppGrasp(m.model);
  const double *solution = Cbc_bestSolution(m.model);
  if (result != 1 || !solution)
    m.bad("standalone did not retain a solution");
  if (!m.incumbents || m.finals != 1 || m.afterFinal)
    m.bad("standalone progress events missing or after final");
  if (m.bestDual != -1.0e300)
    m.bad("standalone reported a dual bound");
  if (!m.finalHasIncumbent || !solution
    || fabs(m.finalPrimal - Cbc_getObjValue(m.model)) > 1e-6 * (1 + fabs(m.finalPrimal)))
    m.bad("standalone FINAL differs from the saved solution");
  if (stop && (!m.stopped || Cbc_status(m.model) != 1 || Cbc_secondaryStatus(m.model) != 5))
    m.bad("standalone stop status");
  if (m.lastTime < 0.02)
    m.bad("standalone clock excluded preceding strengthening");
  if (!stop) {
    Monitor search;
    search.model = m.model;
    search.sense = sense;
    Cbc_setProgressCallback(m.model, callback, &search);
    Cbc_setParameter(m.model, "sec", "0");
    Cbc_solve(m.model);
    if (search.finals != 1 || search.lastTime < m.lastTime)
      m.bad("subsequent C solve did not continue the progress clock");
    if (search.problems)
      m.bad("subsequent C solve progress was inconsistent");
    if (!search.finalHasIncumbent || !Cbc_bestSolution(m.model)
      || fabs(search.finalPrimal - Cbc_getObjValue(m.model)) > 1e-6 * (1 + fabs(search.finalPrimal)))
      m.bad("subsequent C solve FINAL differs from its saved solution");
  }
  const bool passed = m.problems == 0;
  printf("  %s: standalone threads=%s stop=%d sense=%.0f events=%d incumbents=%d\n",
    passed ? "ok" : "FAIL", threads, stop, sense, m.events, m.incumbents);
  Cbc_deleteModel(m.model);
  return passed ? 0 : 1;
}

int standaloneNoSolutionAndCsvError()
{
  Monitor m;
  m.model = build(1.0);
  Cbc_setProgressCallback(m.model, callback, &m);
  if (Cbc_runSppGrasp(m.model) != 0 || m.incumbents != 0 || m.finals != 1
    || m.finalHasIncumbent || Cbc_bestSolution(m.model))
    m.bad("inapplicable standalone model reported an incumbent");
  Cbc_deleteModel(m.model);
  m.model = buildSpp();
  Cbc_setParameter(m.model, "progressCsv", "cbc-nonexistent-directory/progress.csv");
  if (Cbc_runSppGrasp(m.model) != -1)
    m.bad("standalone did not report progress CSV open failure");
  Cbc_deleteModel(m.model);
  return m.problems ? 1 : 0;
}
} // namespace

int main(int argc, char **argv)
{
  int failed = 0;
  const bool standaloneOnly = argc == 2 && std::string(argv[1]) == "--standalone";
  if (!standaloneOnly) {
    for (double sense : { 1.0, -1.0 })
      for (const char *threads : { "0", "1", "3" })
        failed += run(sense, threads);
    for (const char *threads : { "0", "1", "3" })
      failed += run(1.0, threads, 3);
    for (const char *threads : { "0", "1", "3" }) {
      failed += runRule('i', 0, threads);
      failed += runRule('g', 0.2, threads);
      failed += runRule('n', 20, threads);
      failed += runRule('t', 0.05, threads);
      failed += runRule('r', 0, threads);
      failed += runRule('c', 0, threads);
    }
    failed += runRule('i', 0, "0", -1.0);
  }
  for (const char *threads : { "1", "3" }) {
    failed += runStandalone(threads, false);
    failed += runStandalone(threads, true);
    failed += runStandalone(threads, false, -1.0);
    failed += runStandalone(threads, true, -1.0);
  }
  failed += standaloneNoSolutionAndCsvError();
  if (failed) {
    printf("progress callback tests FAILED (%d)\n", failed);
    return 1;
  }
  printf("progress callback tests passed\n");
  return 0;
}
