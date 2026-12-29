// Copyright (C) 2026 Lucas Assuncao and others.  All Rights Reserved.
// This code is licensed under the terms of the Eclipse Public License (EPL).
//
// Kernel Pump primal heuristic.
//
// Author: Lucas Assuncao <lucas.suncao88@gmail.com> (github: assuncao-lucas),
// original implementation written for MIPster, ported to CBC.
//
// Reference: L. Assuncao, S. Urrutia, A. C. Santos (2026), "Kernel pump:
//   Boosting the convergence of the feasibility pump through a kernel
//   search-based decomposition", Mathematical Programming Computation.
//   https://doi.org/10.1007/s12532-026-00333-2

#ifndef CbcHeuristicKernelPump_H
#define CbcHeuristicKernelPump_H

#include <string>
#include <vector>

#include "CbcHeuristic.hpp"

class OsiSolverInterface;

/** Kernel Pump heuristic.
 *
 *  A feasibility heuristic that decomposes the binary variables kernel
 *  search style and runs an inner feasibility heuristic (CBC's own
 *  Feasibility Pump, CbcHeuristicFPump) on a sequence of growing restricted
 *  problems.
 *
 *  1. Solve the LP relaxation, optionally with a modified objective (see
 *     KernelObjective).
 *  2. Split the free binary variables into numberLayers()+1 ranges of
 *     distance to integrality |x - round(x)|, and each range by the sign of
 *     the reduced cost.  The first non-empty group is the initial kernel,
 *     the others are the buckets, in order.
 *  3. Optionally refine the kernel so that its restricted LP is feasible:
 *     solve  min sum x_i (i not in kernel, x_i > 0 in step 1)  over the LP
 *     and absorb every variable that ends up positive.
 *  4. Run the inner heuristic on the problem where every binary outside the
 *     kernel is fixed to zero.  If it fails, add the next bucket to the
 *     kernel and repeat.  Each subproblem gets an equal share of the time
 *     budget; the last one gets whatever is left.
 *
 *  The heuristic stops at the first feasible solution.
 *
 *  When it runs:
 *  - at the root, at most once for each moment listed in rootHooks()
 *    ('L' before cuts, the default; 'c' between cut rounds; 'C' after cuts);
 *  - in the tree, only if a non-legacy schedule was set
 *    (setScheduleMode() followed by enableTreeCalls());
 *  - by default only while there is no incumbent;
 *  - at most maxInvocations() times, if that is positive.
 *
 *  The time used never exceeds maximumTime() nor the time left to the model.
 */
class CBCLIB_EXPORT CbcHeuristicKernelPump : public CbcHeuristic {
public:
  /// Objective used for the LP that builds the kernel and for the inner
  /// heuristic's first LP.
  enum KernelObjective {
    /// The problem's own objective (KP* in the paper).
    KernelObjOriginal = 0,
    /// Minimise the sum of the binary variables (KP- in the paper).
    KernelObjMinBinaries = 1,
    /// Maximise the sum of the binary variables (KP+ in the paper).
    KernelObjMaxBinaries = 2
  };

  /// Heuristic run on each kernel/bucket subproblem.  Only the Feasibility
  /// Pump is implemented; the enum is the extension point for others (for
  /// example a capped sub-MIP or Feasibility Jump), see solveSubproblem().
  enum InnerHeuristic {
    InnerFeasibilityPump = 0
  };

  CbcHeuristicKernelPump();
  CbcHeuristicKernelPump(CbcModel &model);
  CbcHeuristicKernelPump(const CbcHeuristicKernelPump &);
  ~CbcHeuristicKernelPump();

  virtual CbcHeuristic *clone() const override;
  CbcHeuristicKernelPump &operator=(const CbcHeuristicKernelPump &);

  virtual void resetModel(CbcModel *model) override;
  virtual void setModel(CbcModel *model) override;

  /** Run the heuristic.  Returns 1 and fills newSolution/objectiveValue if a
   *  feasible solution better than objectiveValue is found; 0 otherwise. */
  using CbcHeuristic::solution;
  virtual int solution(double &objectiveValue, double *newSolution) override;

  inline void setKernelObjective(KernelObjective value) { kernelObjective_ = value; }
  inline KernelObjective kernelObjective() const { return kernelObjective_; }

  inline void setInnerHeuristic(InnerHeuristic value) { innerHeuristic_ = value; }
  inline InnerHeuristic innerHeuristic() const { return innerHeuristic_; }

  /// Number of distance-to-integrality layers (kappa in the paper).
  /// There are at most numberLayers()+1 layers.  Default: 10.
  inline void setNumberLayers(int value) { numberLayers_ = value; }
  inline int numberLayers() const { return numberLayers_; }

  /// Time budget in seconds for one call (also capped by the model's own
  /// time limit).  Default: 60.
  inline void setMaximumTime(double value) { maximumTime_ = value; }
  inline double maximumTime() const { return maximumTime_; }

  /// Maximum number of pumping passes per Feasibility Pump call, i.e. per
  /// kernel/bucket subproblem.  Default: 100.
  inline void setMaximumPasses(int value) { maximumPasses_ = value; }
  inline int maximumPasses() const { return maximumPasses_; }

  /// Whether to refine the initial kernel until its restricted LP is
  /// feasible (step 3 above).  Default: true.
  inline void setRefineKernel(bool value) { refineKernel_ = value; }
  inline bool refineKernel() const { return refineKernel_; }

  /// Do not run when an incumbent already exists.  Default: true.
  inline void setSkipIfHasIncumbent(bool value) { skipIfHasIncumbent_ = value; }
  inline bool skipIfHasIncumbent() const { return skipIfHasIncumbent_; }

protected:
  /** Solves one kernel/bucket subproblem with the inner heuristic.
   *
   *  \p subproblem is the LP relaxation with every binary outside the
   *  current kernel fixed to zero, carrying the kernel objective.  On
   *  success, writes a solution that is feasible for \p subproblem (and so
   *  for the original problem) into \p solution and returns true.
   *  \p lastSubproblem is true for the final subproblem, which holds every
   *  binary variable.  Override, or add a case, to plug in another inner
   *  heuristic.
   */
  virtual bool solveSubproblem(const OsiSolverInterface *subproblem,
    double timeLimit, bool lastSubproblem, double *solution);

  /// Feasibility Pump inner heuristic (CbcHeuristicFPump).
  bool solveSubproblemWithFeasibilityPump(const OsiSolverInterface *subproblem,
    double timeLimit, double *solution);

  /// Replaces \p solver's objective by the kernel objective.
  void applyKernelObjective(OsiSolverInterface *solver,
    const std::vector< int > &binaries) const;

  /** Splits \p binaries into the initial kernel and the buckets.
   *  \p lp must already carry the kernel objective; it is solved here.
   *  Returns false if the LP could not be solved to optimality. */
  bool buildKernelAndBuckets(OsiSolverInterface *lp,
    const std::vector< int > &binaries, std::vector< int > &kernel,
    std::vector< std::vector< int > > &buckets) const;

  /** Absorbs variables into \p kernel until the LP restricted to it is
   *  feasible (or no more variables help).  \p lp is the kernel LP, solved
   *  and with its full bounds; \p candidates are the binaries that were
   *  positive in its solution.  Returns true if the restricted LP is
   *  feasible. */
  bool refineInitialKernel(const OsiSolverInterface *lp,
    const std::vector< int > &binaries, const std::vector< int > &candidates,
    std::vector< char > &inKernel) const;

  /// Limits the next LP solve on \p solver to the time left.
  void setLpTimeLimit(OsiSolverInterface *solver) const;

  /// Seconds left before the heuristic's own deadline (and the model's).
  double secondsLeft() const;

  /// True if the heuristic must give up (time limit or user interrupt).
  bool mustStop() const;

  /// True if \p solution satisfies bounds, rows and integrality of the
  /// model's solver.
  bool isFeasible(const double *solution) const;

protected:
  KernelObjective kernelObjective_ = KernelObjMinBinaries;
  InnerHeuristic innerHeuristic_ = InnerFeasibilityPump;
  int numberLayers_ = 10;
  double maximumTime_ = 60.0;
  int maximumPasses_ = 100;
  bool refineKernel_ = true;
  bool skipIfHasIncumbent_ = true;
  /// Deadline of the current call, on the model's clock.
  double deadline_ = 0.0;
  /// Root hooks already served ('L', 'c', 'C').
  std::string hooksDone_;
};

#endif // CbcHeuristicKernelPump_H
