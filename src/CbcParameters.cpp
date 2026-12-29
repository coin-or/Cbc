/*
  Copyright (C) 2007, Lou Hafer, International Business Machines Corporation
  and others.  All Rights Reserved.

  This code is licensed under the terms of the Eclipse Public License (EPL).

*/

#include "CoinPragma.hpp"

#include <cassert>
#include <iostream>

#include "CbcParameters.hpp"
#include "CbcParamUtils.hpp"
#include "CbcProblemClassifier.hpp"

/*
  Constructor for parameters class.

  Set up defaults. Note that prototypes for
  cut generators and heuristics will be created on demand; see the access
  functions.

  Once this structure settles down, simple intialisation should move up to
  the standard `:' block. In the meantime, this avoids complaints about
  ordering.
*/

CbcParameters::CbcParameters()
  : parameters_(CbcParam::LASTPARAM)
  , model_(0)
  , clpParameters_(ClpParameters(true))
{

  init(DefaultStrategy);
}

// ###########################################################################
// ###########################################################################

CbcParameters::CbcParameters(int strategy)
  : parameters_(CbcParam::LASTPARAM)
  , model_(0)
{
  init(strategy);
}

// ###########################################################################
// ###########################################################################

void CbcParameters::init(int strategy)
{

  // First, initialize Clp parameters
  switch (strategy) {
  case DefaultStrategy:
  default:
    // already done clpParameters_.init(ClpParameters::DefaultStrategy);
    break;
  }

  for (int i = 0; i < parameters_.size(); i++) {
    parameters_[i] = new CbcParam();
  }

  dfltDirectory_ = "";
  lastMpsIn_ = "";
  allowImportErrors_ = false;
  lastSolnOut_ = "stdout";
  printMode_ = 0;
  printMask_ = "";
#ifndef CLP_OUTPUT_FORMAT
  outputPrecision_ = "%15.15g";
#else
  outputPrecision_ = "CLP_OUTPUT_FORMAT";
#endif
  noPrinting_ = false;
  printWelcome_ = true;
  useSignalHandler_ = false;

  verbose_ = 0;
  paramsProcessed_ = 0;
  defaultSettings_ = true;

  debugCreate_ = "";
  debugFile_ = "";
  debugSol_.numCols_ = -1;
  debugSol_.values_ = 0;

  printOpt_ = 0;

  /*
      Assigning us_en to cur_lang_ is entirely bogus, but CoinMessages::Language
      does not provide an `unspecified' code.
    */
  msgHandler_ = new CoinMessageHandler();
  ourMsgHandler_ = true;
  cur_lang_ = CoinMessages::us_en;
  msgs_ = 0;
  logLvl_ = 1;
  lpLogLvl_ = 1;

  totalTime_ = 0.0;

  model_ = 0;
  dfltSolver_ = 0;
  goodModel_ = false;
  bab_.majorStatus_ = CbcParameters::BACInvalid;
  bab_.minorStatus_ = CbcParameters::BACmInvalid;
  bab_.where_ = CbcParameters::BACwInvalid;
  bab_.haveAnswer_ = false;
  bab_.answerSolver_ = 0;

  // Bare on/off-mode scalars. These mirror the CbcParam keyword defaults set
  // further below (setDefaults()/setDefault() calls), but must also be given
  // a real value here: leaving them uninitialized means every later copy
  // (CbcParameters::operator=(), used on every CbcMain1() invocation) reads
  // uninitialized memory, which is undefined behaviour and reliably aborts
  // under UndefinedBehaviorSanitizer (invalid load for enum type OnOffMode).
  CPXMode_ = CbcParameters::ParamOff;
  doHeuristicMode_ = CbcParameters::ParamOff;
  importErrorsMode_ = CbcParameters::ParamOff;
  messagePrefixMode_ = CbcParameters::ParamOff;
  preProcNamesMode_ = CbcParameters::ParamOn;
  SOSMode_ = CbcParameters::ParamOff;
  useSolutionMode_ = CbcParameters::ParamOff;

  // Same story for these bare enum-mode scalars: each mirrors a CbcParam
  // keyword default set below (setup()/setDefault()), but was never actually
  // assigned here, leaving them uninitialized (UB on every later copy).
  commandDisplayMode_ = CbcParameters::displayAll; // "more" (default)
  clqStrMode_ = CbcParameters::ClqStrBoth; // "both"
  branchPriority_ = CbcParameters::BPOff; // "off"
  checkTimeMode_ = CbcParameters::CHECKmore; // "often"
  cutoffMode_ = CbcParameters::COOff; // "off"
  intPrintMode_ = CbcParameters::PMNormal; // "normal"
  nodeStrategy_ = CbcParameters::NSHybrid; // "hybrid"
  orbitalStrategy_ = CbcParameters::OBOff; // "off"
  sosStrategy_ = CbcParameters::SOSOff; // "off"
  strategyMode_ = CbcParameters::StrategyDefault; // "default"
  clockType_ = CbcParameters::ClockElapsed; // "elapsed"
  cgraphMode_ = CbcParameters::CGraphOn; // "on"
  lpMethod_ = CbcParameters::LPDual; // "dual"

  preProcess_ = CbcParameters::IPPSOS;
  cutDepth_ = -1;

  probing_.mode_ = CbcParameters::CGIfMove;
  probing_.proto_ = 0;
  probing_.usingObjective_ = true;
  probing_.maxPass_ = 3;
  probing_.maxPassRoot_ = 3;
  probing_.maxProbe_ = 10;
  probing_.maxProbeRoot_ = 50;
  probing_.maxLook_ = 10;
  probing_.maxLookRoot_ = 50;
  probing_.maxElements_ = 200;
  probing_.rowCuts_ = 3;

  clique_.mode_ = CbcParameters::CGRoot;
  clique_.proto_ = 0;
  clique_.starCliqueReport_ = false;
  clique_.rowCliqueReport_ = false;
  clique_.minViolation_ = 0.1;

  flow_.mode_ = CbcParameters::CGIfMove;
  flow_.proto_ = 0;

  gomory_.mode_ = CbcParameters::CGIfMove;
  gomory_.proto_ = 0;
  gomory_.limit_ = 50;
  gomory_.limitAtRoot_ = 512;

  knapsack_.mode_ = CbcParameters::CGIfMove;
  knapsack_.proto_ = 0;

  // landp_mode_ = CbcParameters::CGOff ;
  // landp_.proto_ = 0 ;

  mir_.mode_ = CbcParameters::CGIfMove;
  mir_.proto_ = 0;

#if 0
  oddHole_.mode_ = CbcParameters::CGOff;
  oddHole_.proto_ = 0;
#endif

  redSplit_.mode_ = CbcParameters::CGRoot;
  redSplit_.proto_ = 0;

  twomir_.mode_ = CbcParameters::CGRoot;
  twomir_.proto_ = 0;
  twomir_.maxElements_ = 250;

  fpump_.mode_ = CbcParameters::HeurOn;
  fpump_.proto_ = 0;
  fpump_.initialTune_ = -1;
  fpump_.iters_ = 0;

  combine_.mode_ = CbcParameters::HeurOn;
  combine_.proto_ = 0;
  combine_.trySwap_ = 1;

  greedyCover_.mode_ = CbcParameters::HeurOn;
  greedyCover_.proto_ = 0;
  greedyEquality_.mode_ = CbcParameters::HeurOn;
  greedyEquality_.proto_ = 0;

  localTree_.mode_ = CbcParameters::HeurOff;
  localTree_.proto_ = 0;
  localTree_.soln_ = 0;
  localTree_.range_ = 10;
  localTree_.typeCuts_ = 0;
  localTree_.maxDiverge_ = 0;
  localTree_.timeLimit_ = 10000;
  localTree_.nodeLimit_ = 2000;
  localTree_.refine_ = true;

  rounding_.mode_ = CbcParameters::HeurOn;
  rounding_.proto_ = 0;

  djFix_.mode_ = CbcParameters::ParamOff;
  djFix_.threshold_ = 1.0e100;

  artVar_.mode_ = CbcParameters::ParamOff;
  artVar_.threshold_ = 0.0;

  priorityMode_ = CbcParameters::BPOff;
  /*
      The value for numBeforeTrust is as recommended by Achterberg. Cbc's
      implementation doesn't really have a parameter equivalent to Achterberg's
      dynamic limit on number of strong branching evaluations, so go with a
     fairly large default. As of 06.12.16, the magic number for shadow price
     mode meant `use shadow prices (penalties, I think) if there's no strong
     branching info'.
    */
  chooseStrong_.numBeforeTrust_ = 8;
  chooseStrong_.numStrong_ = 100;
  chooseStrong_.shadowPriceMode_ = 1;

  addCbcParams();
  addCbcModelParams();
  setDefaults(strategy);

  return;
}

// ###########################################################################
// ###########################################################################

/*
  Note that we don't want to delete dfltSolver_ here because it's just a
  copy of the pointer held in the solvers map over in CbcGenSolvers.cpp.
*/
CbcParameters::~CbcParameters()
{
  // TODO Do we own pointer here?
  for (int i = 0; i < parameters_.size(); i++) {
    delete parameters_[i];
  }

#ifndef CBC_CLUMSY_CODING
  if (model_)
    delete model_;
#endif
  if (bab_.answerSolver_)
    delete bab_.answerSolver_;

  if (probing_.proto_)
    delete probing_.proto_;
  if (clique_.proto_)
    delete clique_.proto_;
  if (flow_.proto_)
    delete flow_.proto_;
  if (gomory_.proto_)
    delete gomory_.proto_;
  if (knapsack_.proto_)
    delete knapsack_.proto_;
  if (mir_.proto_)
    delete mir_.proto_;
#if 0
  if (oddHole_.proto_)
    delete oddHole_.proto_;
#endif
  if (redSplit_.proto_)
    delete redSplit_.proto_;
  if (twomir_.proto_)
    delete twomir_.proto_;

  if (fpump_.proto_)
    delete fpump_.proto_;
  if (combine_.proto_)
    delete combine_.proto_;
  if (greedyCover_.proto_)
    delete greedyCover_.proto_;
  if (greedyEquality_.proto_)
    delete greedyEquality_.proto_;
  if (rounding_.proto_)
    delete rounding_.proto_;

  if (msgHandler_ && ourMsgHandler_)
    delete msgHandler_;
  if (msgs_)
    delete msgs_;

  return;
}

// ###########################################################################
// ###########################################################################

CbcParameters &CbcParameters::operator=(const CbcParameters &rhs)
{
  if (this == &rhs)
    return *this;

  // Deep-copy the Cbc parameter vector.
  for (int i = 0; i < (int)parameters_.size(); i++)
    delete parameters_[i];
  parameters_.resize(rhs.parameters_.size());
  for (int i = 0; i < (int)rhs.parameters_.size(); i++)
    parameters_[i] = rhs.parameters_[i] ? rhs.parameters_[i]->clone() : nullptr;

  // Fix up back-pointers stored inside each CbcParam.
  // addCbcParams() sets setParameters(this) and setModel(model_) for each
  // parameter that cares; replicate that here after the clone.
  for (int i = 0; i < (int)parameters_.size(); i++) {
    if (parameters_[i]) {
      CbcParam *p = dynamic_cast< CbcParam * >(parameters_[i]);
      if (p) {
        p->setParameters(this);
        if (model_)
          p->setModel(model_);
      }
    }
  }

  // Deep-copy ClpParameters (its own operator= handles the param vector).
  clpParameters_ = rhs.clpParameters_;

  // Message handler.
  if (msgHandler_ && ourMsgHandler_)
    delete msgHandler_;
  if (rhs.msgHandler_ && rhs.ourMsgHandler_) {
    msgHandler_ = rhs.msgHandler_->clone();
    ourMsgHandler_ = true;
  } else {
    msgHandler_ = rhs.msgHandler_;
    ourMsgHandler_ = false;
  }

  // Messages object.
  if (msgs_)
    delete msgs_;
  msgs_ = rhs.msgs_ ? new CoinMessages(*rhs.msgs_) : nullptr;

  // answerSolver.
  if (bab_.answerSolver_)
    delete bab_.answerSolver_;
  bab_.answerSolver_ = rhs.bab_.answerSolver_ ? rhs.bab_.answerSolver_->clone() : nullptr;

  // Proto objects for cut generators owned by this class.
#define CLONE_PROTO(field)                                                                                        \
  do {                                                                                                            \
    if (field.proto_)                                                                                             \
      delete field.proto_;                                                                                        \
    field.proto_ = rhs.field.proto_ ? static_cast< decltype(field.proto_) >(rhs.field.proto_->clone()) : nullptr; \
  } while (0)

  CLONE_PROTO(probing_);
  CLONE_PROTO(clique_);
  CLONE_PROTO(flow_);
  CLONE_PROTO(gomory_);
  CLONE_PROTO(knapsack_);
  CLONE_PROTO(mir_);
  CLONE_PROTO(redSplit_);
  CLONE_PROTO(twomir_);

  // Proto objects for heuristics owned by this class.
  CLONE_PROTO(fpump_);
  CLONE_PROTO(combine_);
  CLONE_PROTO(greedyCover_);
  CLONE_PROTO(greedyEquality_);
  CLONE_PROTO(rounding_);

#undef CLONE_PROTO

  // Scalar / struct members (no ownership).
  dfltDirectory_ = rhs.dfltDirectory_;
  lastMpsIn_ = rhs.lastMpsIn_;
  allowImportErrors_ = rhs.allowImportErrors_;
  lastSolnOut_ = rhs.lastSolnOut_;
  printMode_ = rhs.printMode_;
  printOpt_ = rhs.printOpt_;
  printMask_ = rhs.printMask_;
  outputPrecision_ = rhs.outputPrecision_;
  noPrinting_ = rhs.noPrinting_;
  printWelcome_ = rhs.printWelcome_;
  useSignalHandler_ = rhs.useSignalHandler_;
  verbose_ = rhs.verbose_;
  paramsProcessed_ = rhs.paramsProcessed_;
  setByUser_ = rhs.setByUser_;
  defaultSettings_ = rhs.defaultSettings_;
  debugCreate_ = rhs.debugCreate_;
  debugFile_ = rhs.debugFile_;
  debugSol_ = rhs.debugSol_;
  totalTime_ = rhs.totalTime_;
  // model_ and dfltSolver_ are not owned here — just copy pointers.
  model_ = rhs.model_;
  dfltSolver_ = rhs.dfltSolver_;
  goodModel_ = rhs.goodModel_;
  bab_.majorStatus_ = rhs.bab_.majorStatus_;
  bab_.minorStatus_ = rhs.bab_.minorStatus_;
  bab_.where_ = rhs.bab_.where_;
  bab_.haveAnswer_ = rhs.bab_.haveAnswer_;
  djFix_ = rhs.djFix_;
  artVar_ = rhs.artVar_;
  priorityMode_ = rhs.priorityMode_;
  chooseStrong_ = rhs.chooseStrong_;
  preProcess_ = rhs.preProcess_;
  cutDepth_ = rhs.cutDepth_;
  cutLength_ = rhs.cutLength_;
  cutPassInTree_ = rhs.cutPassInTree_;
  clique_.starCliqueReport_ = rhs.clique_.starCliqueReport_;
  clique_.rowCliqueReport_ = rhs.clique_.rowCliqueReport_;
  clique_.minViolation_ = rhs.clique_.minViolation_;
  clique_.mode_ = rhs.clique_.mode_;
  gmi_ = rhs.gmi_;
  laGomory_ = rhs.laGomory_;
  landP_ = rhs.landP_;
  laTwomir_ = rhs.laTwomir_;
  oddWheel_ = rhs.oddWheel_;
  residCap_ = rhs.residCap_;
  redSplit2_ = rhs.redSplit2_;
  zeroHalf_ = rhs.zeroHalf_;
  twomir_.maxElements_ = rhs.twomir_.maxElements_;
  probing_.usingObjective_ = rhs.probing_.usingObjective_;
  probing_.maxPass_ = rhs.probing_.maxPass_;
  probing_.maxPassRoot_ = rhs.probing_.maxPassRoot_;
  probing_.maxProbe_ = rhs.probing_.maxProbe_;
  probing_.maxProbeRoot_ = rhs.probing_.maxProbeRoot_;
  probing_.maxLook_ = rhs.probing_.maxLook_;
  probing_.maxLookRoot_ = rhs.probing_.maxLookRoot_;
  probing_.maxElements_ = rhs.probing_.maxElements_;
  probing_.rowCuts_ = rhs.probing_.rowCuts_;
  probing_.mode_ = rhs.probing_.mode_;
  doHeuristicMode_ = rhs.doHeuristicMode_;
  combine_.trySwap_ = rhs.combine_.trySwap_;
  combine_.mode_ = rhs.combine_.mode_;
  crossover_ = rhs.crossover_;
  dins_ = rhs.dins_;
  divingc_ = rhs.divingc_;
  divingf_ = rhs.divingf_;
  divingg_ = rhs.divingg_;
  divingl_ = rhs.divingl_;
  divingp_ = rhs.divingp_;
  divingv_ = rhs.divingv_;
  dw_ = rhs.dw_;
  fpump_.iters_ = rhs.fpump_.iters_;
  fpump_.initialTune_ = rhs.fpump_.initialTune_;
  fpump_.tune_ = rhs.fpump_.tune_;
  fpump_.tune2_ = rhs.fpump_.tune2_;
  fpump_.cutoff_ = rhs.fpump_.cutoff_;
  fpump_.increment_ = rhs.fpump_.increment_;
  fpump_.mode_ = rhs.fpump_.mode_;
  greedyCover_.mode_ = rhs.greedyCover_.mode_;
  greedyEquality_.mode_ = rhs.greedyEquality_.mode_;
  naive_ = rhs.naive_;
  pivotAndFix_ = rhs.pivotAndFix_;
  proximity_ = rhs.proximity_;
  randRound_ = rhs.randRound_;
  rens_ = rhs.rens_;
  rins_ = rhs.rins_;
  rounding_.mode_ = rhs.rounding_.mode_;
  vnd_ = rhs.vnd_;
  randomDivingMode_ = rhs.randomDivingMode_;
  localTree_ = rhs.localTree_;
  extraDbl3_ = rhs.extraDbl3_;
  extraDbl4_ = rhs.extraDbl4_;
  extraDbl5_ = rhs.extraDbl5_;
  smallBaB_ = rhs.smallBaB_;
  tightenFactor_ = rhs.tightenFactor_;
  mixedRoundStrategy_ = rhs.mixedRoundStrategy_;
  bkPivotStrategy_ = rhs.bkPivotStrategy_;
  bkMaxCalls_ = rhs.bkMaxCalls_;
  bkClqExtMethod_ = rhs.bkClqExtMethod_;
  cppMode_ = rhs.cppMode_;
  depthMiniBaB_ = rhs.depthMiniBaB_;
  diveOpt_ = rhs.diveOpt_;
  diveOptSolves_ = rhs.diveOptSolves_;
  experiment_ = rhs.experiment_;
  extraInt1_ = rhs.extraInt1_;
  extraInt2_ = rhs.extraInt2_;
  extraInt3_ = rhs.extraInt3_;
  extraInt4_ = rhs.extraInt4_;
  heurOptions_ = rhs.heurOptions_;
  maxSavedSols_ = rhs.maxSavedSols_;
  maxSlowCuts_ = rhs.maxSlowCuts_;
  moreMoreOptions_ = rhs.moreMoreOptions_;
  multipleRoots_ = rhs.multipleRoots_;
  oddWextMethod_ = rhs.oddWextMethod_;
  options_ = rhs.options_;
  outputFormat_ = rhs.outputFormat_;
  processTune_ = rhs.processTune_;
  randomSeed_ = rhs.randomSeed_;
  strongStrategy_ = rhs.strongStrategy_;
  testOsi_ = rhs.testOsi_;
  threads_ = rhs.threads_;
  userCbc_ = rhs.userCbc_;
  vubTry_ = rhs.vubTry_;
  commandDisplayMode_ = rhs.commandDisplayMode_;
  clqStrMode_ = rhs.clqStrMode_;
  branchPriority_ = rhs.branchPriority_;
  checkTimeMode_ = rhs.checkTimeMode_;
  cutoffMode_ = rhs.cutoffMode_;
  intPrintMode_ = rhs.intPrintMode_;
  nodeStrategy_ = rhs.nodeStrategy_;
  orbitalStrategy_ = rhs.orbitalStrategy_;
  sosStrategy_ = rhs.sosStrategy_;
  strategyMode_ = rhs.strategyMode_;
  clockType_ = rhs.clockType_;
  cgraphMode_ = rhs.cgraphMode_;
  lpMethod_ = rhs.lpMethod_;
  CPXMode_ = rhs.CPXMode_;
  importErrorsMode_ = rhs.importErrorsMode_;
  messagePrefixMode_ = rhs.messagePrefixMode_;
  preProcNamesMode_ = rhs.preProcNamesMode_;
  SOSMode_ = rhs.SOSMode_;
  useSolutionMode_ = rhs.useSolutionMode_;
  cur_lang_ = rhs.cur_lang_;
  logLvl_ = rhs.logLvl_;
  lpLogLvl_ = rhs.lpLogLvl_;

  return *this;
}

// ###########################################################################
// ###########################################################################

int CbcParameters::matches(std::string field, int &numberMatches)
{
  int firstMatch = -1;
  for (int iParam = 0; iParam < (int)parameters_.size(); iParam++) {
    int match = parameters_[iParam]->matches(field);
    if (match == 1) {
      numberMatches = 1;
      return iParam;
    } else {
      if (match) {
        if (firstMatch < 0) {
          firstMatch = iParam;
        }
        numberMatches++;
      }
    }
  }
  return firstMatch < 0 ? CbcParam::INVALID : firstMatch;
}

// ###########################################################################
// ###########################################################################

// some help strings that repeat for many options
#define CUTS_LONGHELP                                                         \
  "Value 'on' enables the cut generator and CBC will try it in the branch "   \
  "and cut tree (see cutDepth on how to fine tune the behavior). Value "      \
  "'root' lets CBC run the cut generator generate only at the root node. "    \
  "Value 'ifmove' lets CBC use the cut generator in the tree if it looks as " \
  "if it is doing some good and moves the objective value. Value 'forceon' "  \
  "turns on the cut generator and forces CBC to use it at every node.\n"

// appended to the long help of the cut parameters that accept 'auto'
// (CbcProblemClassifier::autoCutParams(), see setAutoAllowed() below)
#define CUTS_AUTO_LONGHELP                                                    \
  "\nIf this parameter is not given, or is given as 'auto', CBC uses the "    \
  "default setting unless autoTuneCuts recognises the problem class and "     \
  "picks a better one; a value given explicitly always overrides the "        \
  "automatic choice."

#define HEURISTICS_LONGHELP                                                  \
  "Value 'on' means to use the heuristic in each node of the tree, i.e. "    \
  "after preprocessing. Value 'before' means use the heuristic only if "     \
  "option doHeuristics is used. Value 'both' means to use the heuristic if " \
  "option doHeuristics is used and during solve."

// ###########################################################################
// ###########################################################################

/*
  Function to add Cbc parameters to the Cbc parameter
  vector. Where needed, defaults are drawn from CbcParameters.
  This function is a friend of CbcParameters.
*/

void CbcParameters::addCbcParams()
{

  addCbcSolverStrParams();
  addCbcSolverDirParams();
  addCbcSolverFileParams();
  addCbcSolverHelpParams();
  addCbcSolverActionParams();
  addCbcSolverKwdParams();
  addCbcSolverDblParams();
  addCbcSolverIntParams();
  addCbcSolverBoolParams();
  addCbcSolverCutParams();
  addCbcSolverHeurParams();
  addCbcModelParams();

  for (int code = CbcParam::FIRSTPARAM + 1; code < CbcParam::LASTPARAM;
    code++) {
    getParam(code)->setParameters(this);
    getParam(code)->setModel(model_);
    getParam(code)->setParamCode(code);
  }

  // --- Assign semantic topics to every parameter ---

  // Bulk-set: all cut params
  for (int i = CbcParam::FIRSTCUTPARAM + 1; i < CbcParam::LASTCUTPARAM; i++)
    parameters_[i]->setTopic("Cuts");

  // Bulk-set: all heuristic params
  for (int i = CbcParam::FIRSTHEURPARAM + 1; i < CbcParam::LASTHEURPARAM; i++)
    parameters_[i]->setTopic("Heuristics");

  // Bulk-set: file params
  for (int i = CbcParam::FIRSTFILEPARAM + 1; i < CbcParam::LASTFILEPARAM; i++)
    parameters_[i]->setTopic("I/O");

  // Bulk-set: directory params
  for (int i = CbcParam::FIRSTDIRECTORYPARAM + 1; i < CbcParam::LASTDIRECTORYPARAM; i++)
    parameters_[i]->setTopic("I/O");

  // Action params — I/O actions
  for (int code : { CbcParam::IMPORT, CbcParam::EXPORT,
         CbcParam::READMODEL, CbcParam::READMODEL_OLD,
         CbcParam::WRITEMODEL, CbcParam::WRITEMODEL_OLD,
         CbcParam::WRITEPRESOLVEDMODEL,
         CbcParam::READMIPSTART, CbcParam::READPRIORITIES,
         CbcParam::READSOL,
         CbcParam::PRINTSOL, CbcParam::WRITESOL,
         CbcParam::WRITESOL_OLD, CbcParam::WRITESOLBINARY,
         CbcParam::WRITESOLBINARY_OLD,
         CbcParam::WRITENEXTSOL,
         CbcParam::WRITEGMPLSOL, CbcParam::WRITEGMPLSOL_OLD,
         CbcParam::WRITESTATS, CbcParam::WRITEFEATURES,
         CbcParam::CHECKSOLUTION })
    parameters_[code]->setTopic("I/O");

  parameters_[CbcParam::DUMPPARAMS]->setTopic("Output");

  // Action params — solving
  parameters_[CbcParam::BAB]->setTopic("Solving");
  parameters_[CbcParam::SOLVECONTINUOUS]->setTopic("Solving");

  // Action params — preprocessing
  parameters_[CbcParam::BOUNDPROP]->setTopic("MIP Preprocessing \u2014 Bound Propagation");
  parameters_[CbcParam::CLIQUESTRENGTHEN]->setTopic("MIP Preprocessing");
  parameters_[CbcParam::STRENGTHENMODEL]->setTopic("MIP Preprocessing");
  parameters_[CbcParam::RUNSPPGRASP]->setTopic("Heuristics");

  // Action params — other
  parameters_[CbcParam::STATISTICS]->setTopic("Output");
  parameters_[CbcParam::OUTDUPROWS]->setTopic("MIP Preprocessing");

  // Keyword params
  parameters_[CbcParam::PREPROCESS]->setTopic("MIP Preprocessing");
  parameters_[CbcParam::BOUNDPROPLEVEL]->setTopic("MIP Preprocessing \u2014 Bound Propagation");
  parameters_[CbcParam::CLQSTRENGTHENING]->setTopic("MIP Preprocessing");
  parameters_[CbcParam::MIPSTARTFIX]->setTopic("I/O");
  parameters_[CbcParam::NODEBOUNDPROP]->setTopic("MIP Preprocessing \u2014 Bound Propagation");
  parameters_[CbcParam::USECGRAPH]->setTopic("Conflict Graph");
  parameters_[CbcParam::STRATEGY]->setTopic("Strategy");
  parameters_[CbcParam::BRANCHPRIORITY]->setTopic("Branching");
  parameters_[CbcParam::NODESTRATEGY]->setTopic("Branching");
  parameters_[CbcParam::ORBITAL]->setTopic("Branching");
  parameters_[CbcParam::SOSPRIORITIZE]->setTopic("Branching");
  parameters_[CbcParam::CUTOFFCONSTRAINT]->setTopic("Solving");
  parameters_[CbcParam::COMMANDPRINTLEVEL]->setTopic("Output");
  parameters_[CbcParam::INTPRINT]->setTopic("Output");
  parameters_[CbcParam::TIMEMODE]->setTopic("Output");
  parameters_[CbcParam::CHECKTIMEFREQ]->setTopic("Output");
  parameters_[CbcParam::LPMETHOD]->setTopic("Solving");
  parameters_[CbcParam::REOPTMETHOD]->setTopic("LP Reoptimization");
  parameters_[CbcParam::REOPTPRESOLVE]->setTopic("LP Reoptimization");
  parameters_[CbcParam::REOPTPERTVALUE]->setTopic("LP Reoptimization");

  // Double params
  parameters_[CbcParam::ARTIFICIALCOST]->setTopic("Heuristics");
  parameters_[CbcParam::DJFIX]->setTopic("MIP Preprocessing");
  parameters_[CbcParam::FAKECUTOFF]->setTopic("Strategy");
  parameters_[CbcParam::FAKEINCREMENT]->setTopic("Strategy");
  parameters_[CbcParam::SMALLBAB]->setTopic("Strategy");
  parameters_[CbcParam::TIGHTENFACTOR]->setTopic("MIP Preprocessing");
  parameters_[CbcParam::LPTIMEFREQ]->setTopic("Output");
  parameters_[CbcParam::FPUMPTIMEFREQ]->setTopic("Output");
  parameters_[CbcParam::PROGRESSMINCHANGE]->setTopic("Output");
  parameters_[CbcParam::PROGRESSINTERVAL]->setTopic("Output");
  parameters_[CbcParam::RINSCLOSEMAXDIST]->setTopic("Heuristics");
  for (int code : { CbcParam::KERNELPUMPTIME, CbcParam::KERNELPUMPLAYERS,
         CbcParam::KERNELPUMPPASSES, CbcParam::KERNELPUMPREFINE,
         CbcParam::KERNELPUMPONLYNOSOL, CbcParam::KERNELPUMPMAXCALLS,
         CbcParam::KERNELPUMPOBJECTIVE, CbcParam::KERNELPUMPORDER,
         CbcParam::KERNELPUMPROOTPLACES })
    parameters_[code]->setTopic("Heuristics");
  parameters_[CbcParam::SPPGRASPTIME]->setTopic("Heuristics");
  parameters_[CbcParam::SPPGRASPWORK]->setTopic("Heuristics");
  parameters_[CbcParam::SPPGRASPARTIFICIAL]->setTopic("Heuristics");
  parameters_[CbcParam::SPPGRASPNOIMPROVE]->setTopic("Heuristics");
  parameters_[CbcParam::SPPGRASPITERATIONS]->setTopic("Heuristics");
  parameters_[CbcParam::SPPGRASPSTAGEFIRSTPERCENT]->setTopic("Heuristics");
  parameters_[CbcParam::SPPGRASPTHREADS]->setTopic("Heuristics");
  parameters_[CbcParam::SPPGRASPDESTROYROWS]->setTopic("Heuristics");
  parameters_[CbcParam::SPPGRASPSTALL]->setTopic("Heuristics");
  parameters_[CbcParam::SPPGRASPDESTROYGROW]->setTopic("Heuristics");
  parameters_[CbcParam::SPPGRASPRELATEDROWS]->setTopic("Heuristics");
  parameters_[CbcParam::SPPGRASPREALSTALLWORK]->setTopic("Heuristics");
  parameters_[CbcParam::SPPGRASPMINNATIVECOVERAGE]->setTopic("Heuristics");
  parameters_[CbcParam::SPPGRASPTUNINGPROFILE]->setTopic("Heuristics");
  parameters_[CbcParam::SPPGRASPFPUMP]->setTopic("Heuristics");
  parameters_[CbcParam::SPPGRASPROOTSEQUENCE]->setTopic("Heuristics");
  parameters_[CbcParam::KNAPSACKCONFLICT]->setTopic("Cuts");
  parameters_[CbcParam::KNAPSACKCONFLICTTOL]->setTopic("Cuts");
  parameters_[CbcParam::KNAPSACKCONFLICTMINROOTGAIN]->setTopic("Cuts");
  parameters_[CbcParam::SPPGRASPROOTKEEPORIGINAL]->setTopic("Heuristics");
  parameters_[CbcParam::SPPGRASPNATIVEPRELP]->setTopic("Heuristics");
  parameters_[CbcParam::KNAPSACKEXTRACUTS]->setTopic("Cuts");

  // Integer params — Cuts
  for (int code : { CbcParam::CUTDEPTH, CbcParam::CUTLENGTH,
         CbcParam::CUTPASSINTREE, CbcParam::STOPCUTSDEPTH, CbcParam::MAXSLOWCUTS,
         CbcParam::AGGREGATEMIXED })
    parameters_[code]->setTopic("Cuts");

  // Integer params — Conflict Graph
  for (int code : { CbcParam::BKPIVOTINGSTRATEGY, CbcParam::BKMAXCALLS,
         CbcParam::BKCLQEXTMETHOD, CbcParam::ODDWEXTMETHOD })
    parameters_[code]->setTopic("Conflict Graph");

  // Integer params — Heuristics
  for (int code : { CbcParam::DIVEOPT, CbcParam::DIVEOPTSOLVES,
         CbcParam::FPUMPITS, CbcParam::FPUMPTUNE,
         CbcParam::FPUMPTUNE2, CbcParam::HEUROPTIONS,
         CbcParam::FPUMPPASSFREQ, CbcParam::DEPTHMINIBAB,
         CbcParam::VUBTRY, CbcParam::DIVEMAXITERTREE,
         CbcParam::DIVEMAXITERROOT })
    parameters_[code]->setTopic("Heuristics");

  // Integer params — Output
  for (int code : { CbcParam::LOGLEVEL, CbcParam::LPLOGLEVEL,
         CbcParam::FLUSHPERNEWLINE, CbcParam::USEUTF8,
         CbcParam::COMPACTTABLES, CbcParam::LPITERFREQ,
         CbcParam::OUTPUTFORMAT, CbcParam::PRINTOPTIONS,
         CbcParam::VERBOSE })
    parameters_[code]->setTopic("Output");

  // Integer params — MIP Preprocessing
  for (int code : { CbcParam::PROCESSTUNE, CbcParam::CPP,
         CbcParam::EXTRAVARIABLES })
    parameters_[code]->setTopic("MIP Preprocessing");
  parameters_[CbcParam::BOUNDPROPMAXROUNDS]->setTopic("MIP Preprocessing \u2014 Bound Propagation");
  parameters_[CbcParam::NODEBOUNDPROPMAXDEPTH]->setTopic("MIP Preprocessing \u2014 Bound Propagation");
  parameters_[CbcParam::NODEBOUNDPROPMINDEPTH]->setTopic("MIP Preprocessing \u2014 Bound Propagation");
  parameters_[CbcParam::NODEBOUNDPROPDEPTHINTERVAL]->setTopic("MIP Preprocessing \u2014 Bound Propagation");

  // Integer params — Strategy
  for (int code : { CbcParam::EXPERIMENT, CbcParam::OPTIONS,
         CbcParam::MOREMOREMIPOPTIONS, CbcParam::MULTIPLEROOTS,
         CbcParam::MAXHOTITS, CbcParam::STRONGSTRATEGY })
    parameters_[code]->setTopic("Strategy");

  // Integer params — other
  parameters_[CbcParam::RANDOMSEED]->setTopic("Solving");
  parameters_[CbcParam::MAXSAVEDSOLS]->setTopic("Solving");
  parameters_[CbcParam::THREADS]->setTopic("Parallelism");

  // Integer params — ZeroHalf tuning (sub-topic of Cuts)
  for (int code : { CbcParam::ZEROHALFROWMAXFRACTIONALCOUNT,
         CbcParam::ZEROHALFROWMAXPAIRCOUNT,
         CbcParam::ZEROHALFSPARSETHRESH, CbcParam::ZEROHALFROOTPERIOD })
    parameters_[code]->setTopic("Cuts");
  parameters_[CbcParam::TWOMIRLENGTH]->setTopic("Cuts");
  parameters_[CbcParam::GOMORYLIMITROOT]->setTopic("Cuts");
  for (int code : { CbcParam::CUTGATEMINCOLS, CbcParam::CUTGATEMAXCOLS,
         CbcParam::REDSPLIT2MAXROWS, CbcParam::REDSPLIT2MAXCUTS,
         CbcParam::REDSPLIT2MAXCOMPUTED, CbcParam::REDSPLIT2MAXBUFFER,
         CbcParam::REDSPLIT2MAXTABELEMENTS,
         CbcParam::REDSPLIT2TIMELIMIT, CbcParam::GMIHOWOFTEN,
         CbcParam::LANDPTIMELIMIT, CbcParam::LANDPCUTTIMELIMIT,
         CbcParam::LANDPMAXCUTSPERROUND,
         CbcParam::CUTFILTERMINCOLS, CbcParam::CUTFILTERMINELEMENTS,
         CbcParam::CUTFILTERMINCANDIDATES,
         CbcParam::CUTFILTERMAXPARALLELISM,
         CbcParam::CUTFILTERALWAYS,
         CbcParam::CLIQUEFILTERMINCOLS,
         CbcParam::CLIQUEFILTERMINCANDIDATES,
         CbcParam::CLIQUEFILTERMAXPARALLELISM,
         CbcParam::CLIQUEFILTERALWAYS,
         CbcParam::IMPLIEDCLIQUEFILTER,
         CbcParam::AUTOTUNECUTS,
         CbcParam::PROBLEMCLASS,
         CbcParam::CUTPASSMULTIPLIER,
         CbcParam::MINDROPMULTIPLIER,
         CbcParam::CUTSKIPMINTRIES, CbcParam::CUTSKIPMISSTHRESHOLD,
         CbcParam::CUTSKIPINITIALPERIOD, CbcParam::CUTSKIPMAXPERIOD,
         CbcParam::CUTSKIPMINCOLS })
    parameters_[code]->setTopic("Cuts");

  // Bool params
  parameters_[CbcParam::SOS]->setTopic("MIP Preprocessing");
  parameters_[CbcParam::SINGLETONBOUNDS]->setTopic("MIP Preprocessing \u2014 Bound Propagation");
  parameters_[CbcParam::PREROOTLPSTRENGTHENING]->setTopic("MIP Preprocessing \u2014 Bound Propagation");
  parameters_[CbcParam::COEFSTRENGTHENING]->setTopic("MIP Preprocessing");
  parameters_[CbcParam::PREROOTKNAPSACKCUTS]->setTopic("MIP Preprocessing");
  parameters_[CbcParam::ROWREDUCTIONS]->setTopic("MIP Preprocessing");
  parameters_[CbcParam::PREPROCNAMES]->setTopic("MIP Preprocessing");
  parameters_[CbcParam::PREPROCTIMES]->setTopic("MIP Preprocessing");
  parameters_[CbcParam::DOHEURISTIC]->setTopic("Heuristics");
  parameters_[CbcParam::USESOLUTION]->setTopic("Heuristics");
  parameters_[CbcParam::MESSAGES]->setTopic("Output");
  parameters_[CbcParam::ERRORSALLOWED]->setTopic("I/O");

  // String params
  parameters_[CbcParam::PRINTMASK]->setTopic("Output");
  parameters_[CbcParam::OUTPUTPRECISION]->setTopic("Output");

  // Model params — Stopping criteria
  for (int code : { CbcParam::TIMELIMIT, CbcParam::MAXNODES,
         CbcParam::MAXSOLS, CbcParam::ALLOWABLEGAP,
         CbcParam::GAPRATIO, CbcParam::CUTOFF,
         CbcParam::MAXNODESNOTIMPROVING,
         CbcParam::MAXSECONDSNOTIMPROVING })
    parameters_[code]->setTopic("Stopping");
  parameters_[CbcParam::MAXMEMORY]->setTopic("Stopping");

  // Model params — Tolerances
  for (int code : { CbcParam::INTEGERTOLERANCE, CbcParam::INCREMENT,
         CbcParam::INFEASIBILITYWEIGHT })
    parameters_[code]->setTopic("Tolerances");

  // Model params — Branching
  for (int code : { CbcParam::STRONGBRANCHING, CbcParam::NUMBERBEFORE,
         CbcParam::COSTSTRATEGY, CbcParam::STRONGBOOSTROWS,
         CbcParam::STRONGBOOSTSIZE })
    parameters_[code]->setTopic("Branching");

  // Model params — Cuts
  parameters_[CbcParam::CUTPASS]->setTopic("Cuts");
  parameters_[CbcParam::ROOTCUTDROPPATIENCE]->setTopic("Cuts");
  parameters_[CbcParam::ROOTCUTFILTERSCORE]->setTopic("Cuts");
  parameters_[CbcParam::ROOTCUTFILTERSCOPE]->setTopic("Cuts");
  parameters_[CbcParam::ROOTCUTREUSEPERIOD]->setTopic("Cuts");
  parameters_[CbcParam::ROOTCUTREUSEMAXCUTS]->setTopic("Cuts");

  // Model params — Strategy
  for (int code : { CbcParam::MIPOPTIONS, CbcParam::MOREMIPOPTIONS,
         CbcParam::NUMBERANALYZE })
    parameters_[code]->setTopic("Strategy");

  // Model params — Solving
  for (int code : { CbcParam::DIRECTION, CbcParam::MAXIMIZE,
         CbcParam::MINIMIZE, CbcParam::REVERSE })
    parameters_[code]->setTopic("Solving");

  return;
}

// ###########################################################################
// ###########################################################################

void CbcParameters::setDefaults(int strategy)
{

  for (int code = CbcParam::FIRSTSTRINGPARAM + 1;
    code < CbcParam::LASTSTRINGPARAM; code++) {
    getParam(code)->setDefault(dfltDirectory_);
  }

  parameters_[CbcParam::DEBUGFILE]->setDefault("");
  parameters_[CbcParam::CSVSTATSFILE]->setDefault(std::string("stats.csv"));
  parameters_[CbcParam::CSVFEATURESFILE]->setDefault(std::string("features.csv"));
  parameters_[CbcParam::EXPORTFILE]->setDefault(std::string("export.mps"));
  parameters_[CbcParam::IMPORTFILE]->setDefault(std::string("import.mps"));
  parameters_[CbcParam::GMPLSOLFILE]->setDefault(std::string("gmpl.sol"));
  parameters_[CbcParam::MIPSTARTFILE]->setDefault(std::string("mipstart.sol"));
  parameters_[CbcParam::MODELFILE]->setDefault(std::string("prob.mod"));
  parameters_[CbcParam::NEXTSOLFILE]->setDefault(std::string("next.sol"));
  parameters_[CbcParam::PROGRESSCSVFILE]->setDefault(std::string(""));
  parameters_[CbcParam::PRINTMASK]->setDefault("");
  parameters_[CbcParam::CUTSWITCHOFF]->setDefault("auto");
  parameters_[CbcParam::MAXMEMORY]->setDefault("");
  parameters_[CbcParam::OUTPUTPRECISION]->setDefault("%15.15g");
  parameters_[CbcParam::PUMPROOTPLACES]->setDefault("");
  parameters_[CbcParam::SPPGRASPTUNINGPROFILE]->setDefault("");
  parameters_[CbcParam::JUMPROOTPLACES]->setDefault("");
  parameters_[CbcParam::KERNELPUMPROOTPLACES]->setDefault("L");
  parameters_[CbcParam::PRIORITYFILE]->setDefault(std::string("priorities.txt"));
  parameters_[CbcParam::SOLUTIONFILE]->setDefault(std::string("opt.sol"));
  parameters_[CbcParam::SOLUTIONBINARYFILE]->setDefault(std::string("solution.file"));
  parameters_[CbcParam::COMMANDPRINTLEVEL]->setDefault("more");

  // Now set up  parameters according to overall strategies
  switch (strategy) {
  case CbcParameters::DefaultStrategy:
    parameters_[CbcParam::CLQSTRENGTHENING]->setDefault("both");
    parameters_[CbcParam::BRANCHPRIORITY]->setDefault("off");
    parameters_[CbcParam::CHECKTIMEFREQ]->setDefault("often");
    parameters_[CbcParam::CUTOFFCONSTRAINT]->setDefault("off");
    parameters_[CbcParam::INTPRINT]->setDefault("normal");
    parameters_[CbcParam::KERNELPUMPOBJECTIVE]->setDefault("minBinaries");
    parameters_[CbcParam::KERNELPUMPORDER]->setDefault("before");
    parameters_[CbcParam::NODESTRATEGY]->setDefault("hybrid");
    parameters_[CbcParam::ORBITAL]->setDefault("off");
    parameters_[CbcParam::PREPROCESS]->setDefault("off");
    parameters_[CbcParam::SOSPRIORITIZE]->setDefault("off");
    parameters_[CbcParam::STRATEGY]->setDefault("default");
    parameters_[CbcParam::TIMEMODE]->setDefault("elapsed");
    parameters_[CbcParam::USECGRAPH]->setDefault("on");
    parameters_[CbcParam::BOUNDPROPLEVEL]->setDefault("milpbt");
    parameters_[CbcParam::LPMETHOD]->setDefault("dual");
    parameters_[CbcParam::REOPTMETHOD]->setDefault("auto");
    parameters_[CbcParam::REOPTPRESOLVE]->setDefault("auto");
    parameters_[CbcParam::REOPTPERTVALUE]->setDefault(-1);
    parameters_[CbcParam::MIPSTARTFIX]->setDefault("integerZero");
    parameters_[CbcParam::NODEBOUNDPROP]->setDefault("on");
    parameters_[CbcParam::BOUNDPROPMAXROUNDS]->setDefault(100);
    parameters_[CbcParam::NODEBOUNDPROPMAXDEPTH]->setDefault(50);
    parameters_[CbcParam::NODEBOUNDPROPMINDEPTH]->setDefault(5);
    parameters_[CbcParam::NODEBOUNDPROPDEPTHINTERVAL]->setDefault(6);
    parameters_[CbcParam::ARTIFICIALCOST]->setDefault(getArtVarThreshold());
    parameters_[CbcParam::DEXTRA3]->setDefault(0.0);
    parameters_[CbcParam::DEXTRA4]->setDefault(0.0);
    parameters_[CbcParam::DEXTRA5]->setDefault(0.0);
    parameters_[CbcParam::DJFIX]->setDefault(getDjFixThreshold());
    parameters_[CbcParam::FAKECUTOFF]->setDefault(0.0);
    parameters_[CbcParam::FAKEINCREMENT]->setDefault(0.0);
    parameters_[CbcParam::SMALLBAB]->setDefault(0.5);
    parameters_[CbcParam::TIGHTENFACTOR]->setDefault(0.0);
    parameters_[CbcParam::RINSCLOSEMAXDIST]->setDefault(0.4);
    parameters_[CbcParam::SPPGRASPTIME]->setDefault(60.0);
    parameters_[CbcParam::SPPGRASPWORK]->setDefault(500.0);
    parameters_[CbcParam::SPPGRASPARTIFICIAL]->setDefault(1.1);
    parameters_[CbcParam::SPPGRASPDESTROYROWS]->setDefault(5);
    parameters_[CbcParam::SPPGRASPSTALL]->setDefault(200);
    parameters_[CbcParam::SPPGRASPSTAGEFIRSTPERCENT]->setDefault(25);
    parameters_[CbcParam::SPPGRASPTHREADS]->setDefault(1);
    parameters_[CbcParam::SPPGRASPITERATIONS]->setDefault(COIN_INT_MAX);
    parameters_[CbcParam::SPPGRASPDESTROYGROW]->setDefault(0.0);
    parameters_[CbcParam::SPPGRASPRELATEDROWS]->setDefault(0.0);
    parameters_[CbcParam::SPPGRASPREALSTALLWORK]->setDefault(0.0);
    parameters_[CbcParam::SPPGRASPMINNATIVECOVERAGE]->setDefault(0.0);
    parameters_[CbcParam::SPPGRASPROOTSEQUENCE]->setDefault("legacy");
    parameters_[CbcParam::KNAPSACKCONFLICT]->setDefault("off");
    parameters_[CbcParam::KNAPSACKCONFLICTTOL]->setDefault(0.0);
    parameters_[CbcParam::KNAPSACKCONFLICTMINROOTGAIN]->setDefault(0.0);
    parameters_[CbcParam::LPTIMEFREQ]->setDefault(5.0);
    parameters_[CbcParam::FPUMPTIMEFREQ]->setDefault(5.0);
    parameters_[CbcParam::PROGRESSMINCHANGE]->setDefault(1.0e-4);
    parameters_[CbcParam::PROGRESSINTERVAL]->setDefault(1.0);
    parameters_[CbcParam::AGGREGATEMIXED]->setDefault(1);
    parameters_[CbcParam::BKPIVOTINGSTRATEGY]->setDefault(3);
    parameters_[CbcParam::BKMAXCALLS]->setDefault(1000);
    parameters_[CbcParam::BKCLQEXTMETHOD]->setDefault(4);
    parameters_[CbcParam::CPP]->setDefault(0);
    parameters_[CbcParam::CUTDEPTH]->setDefault(getCutDepth());
    parameters_[CbcParam::CUTLENGTH]->setDefault(-1);
    parameters_[CbcParam::CUTPASSINTREE]->setDefault(4);
    parameters_[CbcParam::STOPCUTSDEPTH]->setDefault(0);
    parameters_[CbcParam::CUTPASSSMALL]->setDefault(-100);
    parameters_[CbcParam::CUTPASSMEDIUM]->setDefault(100);
    parameters_[CbcParam::CUTPASSLARGE]->setDefault(50);
    parameters_[CbcParam::ROOTCUTDROPPATIENCE]->setDefault(2);
    parameters_[CbcParam::ROOTCUTFILTERSCORE]->setDefault(1);
    parameters_[CbcParam::ROOTCUTFILTERSCOPE]->setDefault(1);
    parameters_[CbcParam::ROOTCUTREUSEPERIOD]->setDefault(0);
    parameters_[CbcParam::ROOTCUTREUSEMAXCUTS]->setDefault(20);
    parameters_[CbcParam::SIZESMALLROWS]->setDefault(500);
    parameters_[CbcParam::SIZESMALLCOLS]->setDefault(500);
    parameters_[CbcParam::SIZELARGECOLS]->setDefault(5000);
    parameters_[CbcParam::MINIMUMDROP]->setDefault(CoinParam::autoDblValue());
    parameters_[CbcParam::SIZEMINIBAB]->setDefault(500);
    parameters_[CbcParam::DEPTHMINIBAB]->setDefault(CoinParam::autoIntValue());
    parameters_[CbcParam::DIVEOPT]->setDefault(-1);
    parameters_[CbcParam::DIVEOPTSOLVES]->setDefault(100);
    parameters_[CbcParam::DIVEMAXITERTREE]->setDefault(CoinParam::autoIntValue());
    parameters_[CbcParam::DIVEMAXITERROOT]->setDefault(CoinParam::autoIntValue());
    parameters_[CbcParam::DUMMY]->setDefault(0);
    parameters_[CbcParam::EXPERIMENT]->setDefault(0);
    parameters_[CbcParam::EXTRA1]->setDefault(-1);
    parameters_[CbcParam::EXTRA2]->setDefault(-1);
    parameters_[CbcParam::EXTRA3]->setDefault(-1);
    parameters_[CbcParam::EXTRA4]->setDefault(-1);
    parameters_[CbcParam::EXTRAVARIABLES]->setDefault(0);
    parameters_[CbcParam::FEASIBILITYJUMPEFFORT]->setDefault(0);
    parameters_[CbcParam::FEASIBILITYJUMPEFFORTMULT]->setDefault(1024);
    parameters_[CbcParam::FEASIBILITYJUMPMAXSOL]->setDefault(1);
    parameters_[CbcParam::FEASIBILITYJUMPSTALL]->setDefault(256);
    parameters_[CbcParam::FEASIBILITYJUMPDEPTH]->setDefault(0);
    parameters_[CbcParam::FEASIBILITYJUMPONLYNOSOL]->setDefault(1);
    parameters_[CbcParam::FEASIBILITYJUMPMAXCALLS]->setDefault(0);
    parameters_[CbcParam::FEASIBILITYJUMPAFTERFPUMP]->setDefault(2);
    parameters_[CbcParam::FPUMPITS]->setDefault(getFeasPumpIters());
    parameters_[CbcParam::KERNELPUMPLAYERS]->setDefault(10);
    parameters_[CbcParam::KERNELPUMPPASSES]->setDefault(100);
    parameters_[CbcParam::KERNELPUMPREFINE]->setDefault(1);
    parameters_[CbcParam::KERNELPUMPONLYNOSOL]->setDefault(1);
    parameters_[CbcParam::KERNELPUMPMAXCALLS]->setDefault(0);
    parameters_[CbcParam::KERNELPUMPTIME]->setDefault(60.0);
    parameters_[CbcParam::FPUMPTUNE]->setDefault(0);
    parameters_[CbcParam::FPUMPTUNE2]->setDefault(0);
    parameters_[CbcParam::HEUROPTIONS]->setDefault(0);
    parameters_[CbcParam::LOGLEVEL]->setDefault(getLogLevel());
    parameters_[CbcParam::LPLOGLEVEL]->setDefault(getLpLogLevel());
    parameters_[CbcParam::LPITERFREQ]->setDefault(0);
    parameters_[CbcParam::FPUMPPASSFREQ]->setDefault(0);
    parameters_[CbcParam::MAXHOTITS]->setDefault(0);
    parameters_[CbcParam::MAXSAVEDSOLS]->setDefault(10);
    parameters_[CbcParam::MAXSLOWCUTS]->setDefault(10);
    // Bit 4194304 = adaptive root cut-generator skip
    // (CbcModel::setCutGeneratorAdaptiveSkip()) on by default: a 2026-09
    // sweep across 442 mip-sanity-data instances (see
    // test/cutskip-sweep, ROOT-FIXTURES.md) found it beat every
    // miss-threshold variant tried on both dual/primal efficiency
    // (gap-closed per second) with a net bbTime reduction, and no
    // regression on the geomean gap-closed metrics. NOTE: any explicit
    // -more2MipOptions=N/keyword from the user fully replaces this
    // default int value (it is not OR'd in), same as every other bit in
    // this bucket.
    parameters_[CbcParam::MOREMOREMIPOPTIONS]->setDefault(4194304);
    parameters_[CbcParam::MULTIPLEROOTS]->setDefault(0);
    parameters_[CbcParam::ODDWEXTMETHOD]->setDefault(2);
    parameters_[CbcParam::OUTPUTFORMAT]->setDefault(2);
    parameters_[CbcParam::OPTIONS]->setDefault(0);
    parameters_[CbcParam::PRINTOPTIONS]->setDefault(0);
    parameters_[CbcParam::PROCESSTUNE]->setDefault(0);
    parameters_[CbcParam::ROOTHEURSCHED]->setDefault(0);
    parameters_[CbcParam::RANDOMSEED]->setDefault(42);
    parameters_[CbcParam::STRONGSTRATEGY]->setDefault(0);
    parameters_[CbcParam::STRONGBOOSTROWS]->setDefault(300);
    parameters_[CbcParam::STRONGBOOSTSIZE]->setDefault(2500);
    parameters_[CbcParam::TESTOSI]->setDefault(-1);
#ifdef CBC_THREAD
    parameters_[CbcParam::THREADS]->setDefault(0);
#endif
    parameters_[CbcParam::USERCBC]->setDefault(0);
    parameters_[CbcParam::VERBOSE]->setDefault(verbose_);
    parameters_[CbcParam::VUBTRY]->setDefault(-1);
    parameters_[CbcParam::TWOMIRLENGTH]->setDefault(500);
    parameters_[CbcParam::GOMORYLIMITROOT]->setDefault(CoinParam::autoIntValue());
    parameters_[CbcParam::CUTGATEMINCOLS]->setDefault(500);
    parameters_[CbcParam::CUTGATEMAXCOLS]->setDefault(50000);
    parameters_[CbcParam::REDSPLIT2MAXROWS]->setDefault(200000);
    parameters_[CbcParam::REDSPLIT2MAXCUTS]->setDefault(10000);
    parameters_[CbcParam::REDSPLIT2MAXCOMPUTED]->setDefault(10000);
    parameters_[CbcParam::REDSPLIT2MAXBUFFER]->setDefault(50000000);
    parameters_[CbcParam::REDSPLIT2MAXTABELEMENTS]->setDefault(25000000);
    parameters_[CbcParam::REDSPLIT2TIMELIMIT]->setDefault(60.0);
    parameters_[CbcParam::GMIHOWOFTEN]->setDefault(1);
    parameters_[CbcParam::LANDPTIMELIMIT]->setDefault(1.0e30);
    parameters_[CbcParam::LANDPCUTTIMELIMIT]->setDefault(1.0e30);
    parameters_[CbcParam::LANDPMAXCUTSPERROUND]->setDefault(5000);
    parameters_[CbcParam::CUTFILTERMINCOLS]->setDefault(500);
    parameters_[CbcParam::CUTFILTERMINELEMENTS]->setDefault(0);
    parameters_[CbcParam::CUTFILTERMINCANDIDATES]->setDefault(10);
    parameters_[CbcParam::CUTFILTERMAXPARALLELISM]->setDefault(0.9);
    parameters_[CbcParam::CUTFILTERALWAYS]->setDefault("off");
    parameters_[CbcParam::CLIQUEFILTERMINCOLS]->setDefault(500);
    parameters_[CbcParam::CLIQUEFILTERMINCANDIDATES]->setDefault(20);
    parameters_[CbcParam::CLIQUEFILTERMAXPARALLELISM]->setDefault(1.0);
    parameters_[CbcParam::CLIQUEFILTERALWAYS]->setDefault("off");
    parameters_[CbcParam::IMPLIEDCLIQUEFILTER]->setDefault("off");
    parameters_[CbcParam::AUTOTUNECUTS]->setDefault("on");
    parameters_[CbcParam::PROBLEMCLASS]->setDefault("auto");
    parameters_[CbcParam::CUTPASSMULTIPLIER]->setDefault(1.0);
    parameters_[CbcParam::MINDROPMULTIPLIER]->setDefault(1.0);
    parameters_[CbcParam::CUTSKIPMINTRIES]->setDefault(3);
    parameters_[CbcParam::CUTSKIPMISSTHRESHOLD]->setDefault(3);
    parameters_[CbcParam::CUTSKIPINITIALPERIOD]->setDefault(5);
    parameters_[CbcParam::CUTSKIPMAXPERIOD]->setDefault(20);
    parameters_[CbcParam::CUTSKIPMINCOLS]->setDefault(500);
    parameters_[CbcParam::SPPGRASPNOIMPROVE]->setDefault(1000);
    parameters_[CbcParam::ZEROHALFROWMAXFRACTIONALCOUNT]->setDefault(-1);
    parameters_[CbcParam::ZEROHALFROWMAXPAIRCOUNT]->setDefault(150000);
    parameters_[CbcParam::ZEROHALFSPARSETHRESH]->setDefault(8000);
    parameters_[CbcParam::ZEROHALFROOTPERIOD]->setDefault(0);
    parameters_[CbcParam::COEFSTRENGTHENING]->setDefault("on");
    parameters_[CbcParam::PREROOTKNAPSACKCUTS]->setDefault("off");
    parameters_[CbcParam::CPX]->setDefault("off");
    parameters_[CbcParam::DOHEURISTIC]->setDefault("off");
    parameters_[CbcParam::ERRORSALLOWED]->setDefault("off");
    parameters_[CbcParam::MESSAGES]->setDefault("off");
    parameters_[CbcParam::PREPROCNAMES]->setDefault("on");
    parameters_[CbcParam::PREPROCTIMES]->setDefault("off");
    parameters_[CbcParam::PREROOTLPSTRENGTHENING]->setDefault("on");
    parameters_[CbcParam::ROWREDUCTIONS]->setDefault("on");
    parameters_[CbcParam::SINGLETONBOUNDS]->setDefault("on");
    parameters_[CbcParam::SOS]->setDefault("off");
    parameters_[CbcParam::USESOLUTION]->setDefault("off");
    parameters_[CbcParam::SPPGRASPROOTKEEPORIGINAL]->setDefault("off");
    parameters_[CbcParam::KNAPSACKEXTRACUTS]->setDefault("off");
    parameters_[CbcParam::SPPGRASPNATIVEPRELP]->setDefault("auto");
    parameters_[CbcParam::CUTSTRATEGY]->setDefault("off");
    parameters_[CbcParam::CLIQUECUTS]->setDefault("root");
    parameters_[CbcParam::FLOWCUTS]->setDefault("ifmove");
    parameters_[CbcParam::GMICUTS]->setDefault("root");
    parameters_[CbcParam::GOMORYCUTS]->setDefault("ifmove");
    parameters_[CbcParam::IMPLIEDCLIQUECUTS]->setDefault("ifmove");
    parameters_[CbcParam::KNAPSACKCUTS]->setDefault("ifmove");
    parameters_[CbcParam::LAGOMORYCUTS]->setDefault("off");
    parameters_[CbcParam::LANDPCUTS]->setDefault("root");
    parameters_[CbcParam::LATWOMIRCUTS]->setDefault("off");
    parameters_[CbcParam::MIRCUTS]->setDefault("ifmove");
    parameters_[CbcParam::ODDWHEELCUTS]->setDefault("ifmove");
    parameters_[CbcParam::PROBINGCUTS]->setDefault("ifmove");
    parameters_[CbcParam::REDSPLITCUTS]->setDefault("off");
    parameters_[CbcParam::REDSPLIT2CUTS]->setDefault("root");
    parameters_[CbcParam::RESIDCAPCUTS]->setDefault("off");
    parameters_[CbcParam::TWOMIRCUTS]->setDefault("ifmove");
    parameters_[CbcParam::ZEROHALFCUTS]->setDefault("ifmove");
    // Value 'auto' = built-in default, unless autoTuneCuts picks for the class
    {
      const std::vector< int > &autoCodes = CbcProblemClassifier::autoCutParams();
      for (size_t i = 0; i < autoCodes.size(); ++i) {
        CoinParam *param = parameters_[autoCodes[i]];
        param->setAutoAllowed();
        // setDefaults() is public, so don't append the text twice
        if (param->longHelp().find("autoTuneCuts") == std::string::npos)
          param->setLongHelp(param->longHelp() + CUTS_AUTO_LONGHELP);
      }
    }
    parameters_[CbcParam::COMBINE]->setDefault("off");
    parameters_[CbcParam::CROSSOVER]->setDefault("off");
    parameters_[CbcParam::DINS]->setDefault("off");
    parameters_[CbcParam::DIVINGC]->setDefault("on");
    parameters_[CbcParam::DIVINGF]->setDefault("off");
    parameters_[CbcParam::DIVINGG]->setDefault("off");
    parameters_[CbcParam::DIVINGL]->setDefault("off");
    parameters_[CbcParam::DIVINGP]->setDefault("off");
    parameters_[CbcParam::DIVINGS]->setDefault("off");
    parameters_[CbcParam::DIVINGV]->setDefault("off");
    parameters_[CbcParam::DW]->setDefault("off");
    parameters_[CbcParam::FEASIBILITYJUMP]->setDefault("on");
    parameters_[CbcParam::FPUMP]->setDefault("on");
    parameters_[CbcParam::KERNELPUMP]->setDefault("off");
    parameters_[CbcParam::GREEDY]->setDefault("on");
    parameters_[CbcParam::HEURISTICSTRATEGY]->setDefault("off");
    parameters_[CbcParam::LOCALTREE]->setDefault("off");
    parameters_[CbcParam::NAIVE]->setDefault("off");
    parameters_[CbcParam::PIVOTANDFIX]->setDefault("off");
#if 0
     parameters_[CbcParam::PIVOTANDCOMPLEMENT]->setDefault("off");
#endif
    parameters_[CbcParam::PROXIMITY]->setDefault("off");
    parameters_[CbcParam::RANDROUND]->setDefault("off");
    parameters_[CbcParam::RENS]->setDefault("off");
    parameters_[CbcParam::RINS]->setDefault("on");
    parameters_[CbcParam::ROUNDING]->setDefault("on");
    parameters_[CbcParam::SPPGRASP]->setDefault("auto");
    parameters_[CbcParam::VND]->setDefault("on");
    parameters_[CbcParam::ALLOWABLEGAP]->setDefault(1.0e-6);
    parameters_[CbcParam::CUTOFF]->setDefault(1.0e50);
    parameters_[CbcParam::DIRECTION]->setDefault("min!imize");
    parameters_[CbcParam::INCREMENT]->setDefault(1.0e-4);
    parameters_[CbcParam::INFEASIBILITYWEIGHT]->setDefault(0.0);
    parameters_[CbcParam::INTEGERTOLERANCE]->setDefault(1.0e-6);
    parameters_[CbcParam::LOGLEVEL]->setDefault(1);
    parameters_[CbcParam::MAXIMIZE]->setType(CoinParam::paramAct);
    parameters_[CbcParam::MAXNODES]->setDefault(COIN_INT_MAX);
    parameters_[CbcParam::MAXNODESNOTIMPROVING]->setDefault(COIN_INT_MAX);
    parameters_[CbcParam::MAXSECONDSNOTIMPROVING]->setDefault(COIN_DBL_MAX);
    parameters_[CbcParam::MAXSOLS]->setDefault(COIN_INT_MAX / 2);
    parameters_[CbcParam::MINIMIZE]->setType(CoinParam::paramAct);
    parameters_[CbcParam::MIPOPTIONS]->setDefault(0);
    parameters_[CbcParam::MOREMIPOPTIONS]->setDefault(0);
#if 0
     parameters_[CbcParam::NUMBERMINI]->setDefault(0);
#endif
    parameters_[CbcParam::NUMBERANALYZE]->setDefault(0);
    parameters_[CbcParam::REVERSE]->setType(CoinParam::paramAct);
    parameters_[CbcParam::CUTPASS]->setDefault(CoinParam::autoIntValue());
    parameters_[CbcParam::GAPRATIO]->setDefault(1.0e-4);
    parameters_[CbcParam::TIMELIMIT]->setDefault(1.0e11);
    parameters_[CbcParam::STRONGBRANCHING]->setDefault(0);
    parameters_[CbcParam::NUMBERBEFORE]->setDefault(10);
    break;
  default:
    std::cout << "Unknown strategy!" << std::endl;
    break;
  }
}

// ###########################################################################
// ###########################################################################

#ifdef CBC_CLUMSY_CODING

struct CbcIntParamToModelEntry {
  CbcParam::CbcParamCode paramCode;
  CbcModel::CbcIntParam modelKey;
};

struct CbcDblParamToModelEntry {
  CbcParam::CbcParamCode paramCode;
  CbcModel::CbcDblParam modelKey;
};

template < typename IntType >
struct CbcParamAcessorsEntry {
  CbcParam::CbcParamCode paramCode;
  void (CbcModel::*setter)(IntType);
  IntType (CbcModel::*getter)() const;
};

void CbcParameters::synchronizeParameter(CbcParam::CbcParamCode paramCode, CbcModel::CbcIntParam modelParam)
{
  if (parameters_[paramCode]->isAuto())
    return; // resolved by CbcSolver from the instance, not a model value
  int value;
  parameters_[paramCode]->getVal(value);
#ifdef PRINT_CBC_CHANGES
  int modelIntValue = model_->getIntParam(modelParam);
  if (value != modelIntValue) {
    const std::string &name = parameters_[paramCode]->name();
    std::cout << "Changing " << name << " from " << modelIntValue << " to " << value << "." << std::endl;
  }
#endif
  model_->setIntParam(modelParam, value);
}

void CbcParameters::synchronizeParameter(CbcParam::CbcParamCode paramCode, CbcModel::CbcDblParam modelParam)
{
  if (parameters_[paramCode]->isAuto())
    return; // resolved by CbcSolver from the instance, not a model value
  double value;
  parameters_[paramCode]->getVal(value);
#ifdef PRINT_CBC_CHANGES
  double modelValue = model_->getDblParam(modelParam);
  if (value != modelValue) {
    const std::string &name = parameters_[paramCode]->name();
    std::cout << "Changing " << name << " from " << modelValue << " to " << value << "." << std::endl;
  }
#endif
  model_->setDblParam(modelParam, value);
}

template < typename IntType >
void CbcParameters::synchronizeParameter(CbcParam::CbcParamCode paramCode, void (CbcModel::*setIntMethod)(IntType), IntType (CbcModel::*getIntMethod)() const)
{
  if (parameters_[paramCode]->isAuto())
    return; // resolved by CbcSolver from the instance, not a model value
  int value; // CbcParam only supports int
  parameters_[paramCode]->getVal(value);
#ifdef PRINT_CBC_CHANGES
  IntType modelIntValue = (model_->*getIntMethod)();
  if (value != modelIntValue) {
    const std::string &name = parameters_[paramCode]->name();
    std::cout << "Changing " << name << " from " << modelIntValue << " to " << value << "." << std::endl;
  }
#endif

  (model_->*setIntMethod)(value);
}

// Synchronize Cbc (and Clp) model - Int and Dbl
void CbcParameters::synchronizeModel()
{
  if (goodModel_) {
    assert(model_);

    static const CbcIntParamToModelEntry paramToModelEntries[] = {
      { CbcParam::MAXNODES, CbcModel::CbcMaxNumNode },
      { CbcParam::MAXNODESNOTIMPROVING, CbcModel::CbcMaxNodesNotImproving },
      { CbcParam::MAXSOLS, CbcModel::CbcMaxNumSol },
    };

    for (const auto &entry : paramToModelEntries)
      synchronizeParameter(entry.paramCode, entry.modelKey);

    static const CbcParamAcessorsEntry< int > intParamsEntries[] = {
      { CbcParam::STRONGBRANCHING, &CbcModel::setNumberStrong, &CbcModel::numberStrong },
      { CbcParam::NUMBERBEFORE, &CbcModel::setNumberBeforeTrust, &CbcModel::numberBeforeTrust },
      { CbcParam::NUMBERANALYZE, &CbcModel::setNumberAnalyzeIterations, &CbcModel::numberAnalyzeIterations },
      { CbcParam::CUTPASSINTREE, &CbcModel::setMaximumCutPasses, &CbcModel::getMaximumCutPasses },
      { CbcParam::STOPCUTSDEPTH, &CbcModel::setStopCutsDepth, &CbcModel::getStopCutsDepth },
      { CbcParam::CUTPASS, &CbcModel::setMaximumCutPassesAtRoot, &CbcModel::getMaximumCutPassesAtRoot },
#ifdef CBC_THREAD
      { CbcParam::THREADS, &CbcModel::setNumberThreads, &CbcModel::getNumberThreads },
#endif
    };

    for (const auto &entry : intParamsEntries)
      synchronizeParameter(entry.paramCode, entry.setter, entry.getter);

    static const CbcParamAcessorsEntry< unsigned int > uIntParamEntries[] = {
      { CbcParam::RANDOMSEED, &CbcModel::setRandomSeed, &CbcModel::getRandomSeed },
    };

    for (const auto &entry : uIntParamEntries)
      synchronizeParameter(entry.paramCode, entry.setter, entry.getter);

    static const CbcDblParamToModelEntry doubleParamEntries[] = {
      { CbcParam::INFEASIBILITYWEIGHT, CbcModel::CbcInfeasibilityWeight },
      { CbcParam::INTEGERTOLERANCE, CbcModel::CbcIntegerTolerance },
      { CbcParam::INCREMENT, CbcModel::CbcCutoffIncrement },
      { CbcParam::ALLOWABLEGAP, CbcModel::CbcAllowableGap },
      { CbcParam::GAPRATIO, CbcModel::CbcAllowableFractionGap },
      { CbcParam::TIMELIMIT, CbcModel::CbcMaximumSeconds },
      { CbcParam::MAXSECONDSNOTIMPROVING, CbcModel::CbcMaxSecondsNotImproving },
    };

    for (const auto &entry : doubleParamEntries)
      synchronizeParameter(entry.paramCode, entry.modelKey);

    // specific case for cutoff
    double doubleValue;
    parameters_[CbcParam::CUTOFF]->getVal(doubleValue);
#ifdef PRINT_CBC_CHANGES
    double modelDoubleValue = model_->getCutoff();
    if (doubleValue != modelDoubleValue)
      printf("changing CUTOFF from %g to %g at line %d\n", modelDoubleValue, doubleValue, __LINE__ + 1);
#endif
    if (fabs(doubleValue) < 1.0e40)
      model_->setCutoff(doubleValue);

    // specific case for maxMemory: a string (may carry a unit suffix, e.g.
    // "10gb") that needs parsing before it can be applied to the model; an
    // empty value means "leave the model's own default (all installed
    // physical memory, if it could be determined) alone".
    std::string maxMemoryStr;
    parameters_[CbcParam::MAXMEMORY]->getVal(maxMemoryStr);
    if (!maxMemoryStr.empty()) {
      double maxMemoryBytes;
      if (CbcParamUtils::parseMemorySize(maxMemoryStr, maxMemoryBytes)) {
#ifdef PRINT_CBC_CHANGES
        double modelMaxMemory = model_->getMaximumMemory();
        if (maxMemoryBytes != modelMaxMemory)
          printf("changing MAXMEMORY from %g to %g at line %d\n", modelMaxMemory, maxMemoryBytes, __LINE__ + 1);
#endif
        model_->setMaximumMemory(maxMemoryBytes);
      } else {
        std::cerr << "Invalid value for maxMemory: `" << maxMemoryStr
                  << "'. Expected a number optionally followed by a unit "
                  << "(b, k/kb, m/mb, g/gb, t/tb), or 'unlimited'/'off'/"
                  << "'none'/'all'. Ignoring." << std::endl;
      }
    }

    if (clpParameters_.getModel())
      clpParameters_.synchronizeModel();
  }
}
#endif

// ###########################################################################
// ###########################################################################

void CbcParameters::addCbcSolverHelpParams()
{
  for (int code = CbcParam::FIRSTHELPPARAM + 1;
    code < CbcParam::LASTHELPPARAM; code++) {
    getParam(code)->setPushFunc(CbcParamUtils::doHelpParam);
    getParam(code)->setType(CoinParam::paramAct);
  }
  // Duplicate help to get correct call
  parameters_[CbcParam::GENERALQUERY]->setup(
    "?", "Print a list of commands", "Print a list of commands",
    CoinParam::displayPriorityNone);

  parameters_[CbcParam::FULLGENERALQUERY]->setup(
    "???", "Print a list of commands with short explanation",
    "Print a list of commands with short explanation",
    CoinParam::displayPriorityNone);

  // Need display parameter to resolve ambiguity
  parameters_[CbcParam::HELP]->setup(
    "help", "Print out version, non-standard options and some help",
    "This prints out some help to get a user started. If you're seeing this "
    "message, you should be past that stage.",
    CoinParam::displayPriorityHigh);
}

// ###########################################################################
// ###########################################################################

void CbcParameters::addCbcSolverActionParams()
{

  for (int code = CbcParam::FIRSTACTIONPARAM + 1;
    code < CbcParam::LASTACTIONPARAM; code++) {
    getParam(code)->setType(CoinParam::paramAct);
  }

  parameters_[CbcParam::BAB]->setup(
    "solv!e", "invoke branch and cut to solve the current problem",
    "This does branch and cut. There are many parameters which can affect "
    "the performance.  First just try with default cbcSettings and look "
    "carefully at the log file.  Did cuts help?  Did they take too long?  "
    "Look at output to see which cuts were effective and then do some "
    "tuning.  You will see that the options for cuts are off, on, root and "
    "ifmove.  Off is obvious, on means that this cut generator will be tried "
    "in the branch and cut tree (you can fine tune using 'depth').  Root "
    "means just at the root node while 'ifmove' means that cuts will be used "
    "in the tree if they look as if they are doing some good and moving the "
    "objective value.  If pre-processing reduced the size of the problem or "
    "strengthened many coefficients then it is probably wise to leave it on. "
    " Switch off heuristics which did not provide solutions.  The other "
    "major area to look at is the search.  Hopefully good solutions were "
    "obtained fairly early in the search so the important point is to select "
    "the best variable to branch on.  See whether strong branching did a "
    "good job - or did it just take a lot of iterations.  Adjust the "
    "strongBranching and trustPseudoCosts parameters.",
    CoinParam::displayPriorityHigh);
  parameters_[CbcParam::BAB]->setPushFunc(CbcParamUtils::doBaCParam);

  parameters_[CbcParam::DEBUG]->setup(
    "debug!In", "Read/write valid solution from/to file",
    "This will read a solution file from the given file name.  It will use "
    "the default directory given by 'directory'.  If no name is supplied, "
    "the previous value will be used. This is initialized to '', i.e. it "
    " must be set.\n\nIf set to create it will create a file called "
    "debug.file after B&C search; if set to createAfterPre it will create "
    "the file before undoing preprocessing.\n\nThe idea is that if you "
    "suspect a bad cut generator and you did not use preprocessing you can "
    "do a good run with debug set to 'create' and then switch on the cuts "
    "you suspect and re-run with debug set to 'debug.file'  Similarly if "
    "you do use preprocessing, but use 'createAfterPre'. The 'create' case"
    "has the same effect as 'saveSolution'.",
    CoinParam::displayPriorityNone);
  parameters_[CbcParam::DEBUG]->setPushFunc(CbcParamUtils::doDebugParam);

  parameters_[CbcParam::DEBUGCUTS]->setup(
    "debugCuts", "Check all cuts against a known optimal solution",
    "Reads an optimal integer solution from a .sol file (the format "
    "produced by -solu) and activates the OsiRowCutDebugger. Every cut "
    "generated during the search is checked against the known optimal; "
    "any cut that excludes the optimal solution is immediately reported "
    "with its coefficients. When preprocessing is active, the solution is "
    "automatically mapped to the preprocessed problem space. Use this to "
    "identify cut generators that incorrectly cut off the optimal solution.",
    CoinParam::displayPriorityNone);

  parameters_[CbcParam::END]->setup(
    "end", "Stops execution",
    "This stops execution; end, exit, quit and stop are synonyms.",
    CoinParam::displayPriorityHigh);
  parameters_[CbcParam::END]->setPushFunc(CbcParamUtils::doExitParam);

#if 1
  parameters_[CbcParam::QUIT]->setup("quit", "Stops cbc execution",
    "This stops the execution of Cbc, end, exit, quit and stop are synonyms",
    CoinParam::displayPriorityHigh);
  parameters_[CbcParam::END]->setPushFunc(CbcParamUtils::doExitParam);

  parameters_[CbcParam::EXIT]->setup("exit", "Stops cbc execution",
    "This stops the execution of Cbc, end, exit, quit and stop are synonyms",
    CoinParam::displayPriorityHigh);
  parameters_[CbcParam::END]->setPushFunc(CbcParamUtils::doExitParam);

  parameters_[CbcParam::STOP]->setup("stop", "Stops cbc execution",
    "This stops the execution of Cbc, end, exit, quit and stop are synonyms",
    CoinParam::displayPriorityHigh);
  parameters_[CbcParam::END]->setPushFunc(CbcParamUtils::doExitParam);
#endif

  parameters_[CbcParam::ENVIRONMENT]->setup(
    "environ!ment", "Read commands from environment",
    "This starts reading from environment variable COIN_ENVIRONMENT.",
    CoinParam::displayPriorityNone);
  parameters_[CbcParam::ENVIRONMENT]->setPushFunc(CbcParamUtils::doNothingParam);

  parameters_[CbcParam::EXPORT]->setup(
    "export", "Export model as mps file",
    "This will write an MPS format file to the given file name.  It will use "
    "the default directory given by 'directory'.  A name of '$' will use the "
    "previous value for the name.  This is initialized to 'default.mps'. It "
    "can be useful to get rid of the original names and go over to using "
    "Rnnnnnnn and Cnnnnnnn.  This can be done by setting 'keepnames' off "
    "before importing mps file.",
    CoinParam::displayPriorityHigh);

  parameters_[CbcParam::IMPORT]->setup(
    "import", "Import model from file",
    "This will read an MPS format file from the given file name.  It will "
    "use the default directory given by 'directory'.  A name of '$' will use "
    "the previous value for the name.  This is initialized to '', i.e., it "
    "must be set.  If you have libgz then it can read compressed files "
    "'xxxxxxxx.gz'.",
    CoinParam::displayPriorityHigh);
  parameters_[CbcParam::IMPORT]->setPushFunc(CbcParamUtils::doImportParam);

  parameters_[CbcParam::OUTDUPROWS]->setup(
    "outDup!licates", "Takes duplicate rows, etc., out of the integer model",
    "", CoinParam::displayPriorityNone);

  parameters_[CbcParam::PRINTSOL]->setup(
    "printS!olution", "writes solution to file (or stdout)",
    "This will write a binary solution file to the file set by solFile.",
    CoinParam::displayPriorityHigh);

  parameters_[CbcParam::PRINTVERSION]->setup(
    "version", "Print version", "", CoinParam::displayPriorityHigh);
  parameters_[CbcParam::PRINTVERSION]->setPushFunc(CbcParamUtils::doVersionParam);

  parameters_[CbcParam::READMIPSTART]->setup(
    "mipS!tart", "reads an initial feasible solution from file",
    "The MIPStart allows one to enter an initial integer feasible solution "
    "to CBC. Values of the main decision variables which are active (have "
    "non-zero values) in this solution are specified in a text  file. The "
    "text file format used is the same of the solutions saved by CBC, but "
    "not all fields are required to be filled. First line may contain the "
    "solution status and will be ignored, remaining lines contain column "
    "indexes, names and values as in this example:\n\n Stopped on iterations "
    "- objective value 57597.00000000\n      0  x(1,1,2,2)               1 "
    "\n      1  x(3,1,3,2)               1 \n      5  v(5,1)                 "
    "  2 \n      33 x(8,1,5,2)               1 \n      ...\n\n Column "
    "indexes are also ignored since pre-processing can change them. There is "
    "no need to include values for continuous or integer auxiliary "
    "variables, since they can be computed based on main decision variables. "
    "Starting CBC with an integer feasible solution can dramatically improve "
    "its performance: several MIP heuristics (e.g. RINS) rely on having at "
    "least one feasible solution available and can start immediately if the "
    "user provides one. Feasibility Pump (FP) is a heuristic which tries to "
    "overcome the problem of taking too long to find feasible solution (or "
    "not finding at all), but it not always succeeds. If you provide one "
    "starting solution you will probably save some time by disabling FP. "
    "\n\n Knowledge specific to your problem can be considered to write an "
    "external module to quickly produce an initial feasible solution - some "
    "alternatives are the implementation of simple greedy heuristics or the "
    "solution (by CBC for example) of a simpler model created just to find a "
    "feasible solution. \n\n Silly options added.  If filename ends .low "
    "then integers not mentioned are set low - also .high, .lowcheap, "
    ".highcheap, .lowexpensive, .highexpensive where .lowexpensive sets "
    "costed ones to make expensive others low. Also if filename starts "
    "empty. then no file is read at all - just actions done. \n\n Question "
    "and suggestions regarding MIPStart can be directed to\n "
    "haroldo.santos@gmail.com. ");

  parameters_[CbcParam::READMODEL]->setup(
    "readM!odel", "Reads problem from a binary save file",
    "This will read the problem saved by 'writeModel' from the file name "
    "set by 'modelFile'.",
    CoinParam::displayPriorityHigh);

  // For backward compatibility
  parameters_[CbcParam::READMODEL_OLD]->setup(
    "restoreM!odel", "Reads problem from a file",
    "This will read the problem saved by 'writeModel' from the file name "
    "set by 'modelFile'.",
    CoinParam::displayPriorityNone);

  parameters_[CbcParam::READPRIORITIES]->setup(
    "readP!riorities", "reads priorities from file",
    "Read priorities from the file name designated by PRIORITYFILE. "
    "File is in csv format with allowed headings - name, number, priority, "
    "direction, up, down, solution.  Exactly one of name and number must be "
    "given.",
    CoinParam::displayPriorityHigh);

  parameters_[CbcParam::SHOWUNIMP]->setup(
    "unimp!lemented", "Report unimplemented commands.", "",
    CoinParam::displayPriorityNone);
  parameters_[CbcParam::SHOWUNIMP]->setPushFunc(CbcParamUtils::doUnimplementedParam);

  parameters_[CbcParam::SOLVECONTINUOUS]->setup(
    "initialS!olve", "Solve to continuous optimum",
    "This just solves the problem to the continuous optimum, without adding "
    "any cuts.",
    CoinParam::displayPriorityHigh);

  parameters_[CbcParam::STATISTICS]->setup(
    "stat!istics", "Print some statistics",
    "This command prints some statistics for the current model. If log level "
    ">1 then more is printed. These are for presolved model if presolve on "
    "(and unscaled).",
    CoinParam::displayPriorityHigh);

#if 0
  // Need to figure out what to do here. Same parameter can't have two names...
  parameters_[CbcParam::STDIN]->setup( "-", "Switch to interactive command line mode", ""
                            CoinParam::displayPriorityNone);
  parameters_[CbcParam::STDIN]->setPushFunc(CbcParamUtils::doNothingParam);
#endif

  parameters_[CbcParam::STDIN]->setup(
    "stdin", "Switch to interactive command line mode", "",
    CoinParam::displayPriorityNone);

  parameters_[CbcParam::UNITTEST]->setup(
    "unitTest", "Do unit test",
    "With -dirMiplib, solves the MIPLIB 3 problems in that directory, one "
    "after another, with the options given on the command line, and "
    "prints a summary of results and times. With -dirSample instead, solves "
    "p0033 and p0201 from the COIN-OR sample problems. Put the directory and "
    "any options before -unitTest, for example: cbc -dirMiplib "
    "../Data/miplib3 -aggregate 5 -unitTest",
    CoinParam::displayPriorityHigh);

  parameters_[CbcParam::WRITEGMPLSOL]->setup(
    "writeGSolu!tion", "Puts glpk solution to file",
    "Will write a glpk solution file to the given file name.  It will use "
    "the default directory given by 'directory'.  A name of '$' will use the "
    "previous value for the name.  This is initialized to 'stdout' (this "
    "defaults to ordinary solution if stdout). If problem created from gmpl "
    "model - will do any reports.",
    CoinParam::displayPriorityHigh);

  // For backward compatibility
  parameters_[CbcParam::WRITEGMPLSOL_OLD]->setup(
    "gsolu!tion", "Puts glpk solution to file (synonym for writeGSolu!tion)",
    "Will write a glpk solution file to the given file name.  It will use "
    "the default directory given by 'directory'.  A name of '$' will use the "
    "previous value for the name.  This is initialized to 'stdout' (this "
    "defaults to ordinary solution if stdout). If problem created from gmpl "
    "model - will do any reports.",
    CoinParam::displayPriorityNone);

  parameters_[CbcParam::WRITEMODEL]->setup(
    "writeM!odel", "save model to binary file",
    "This will write the problem as given, with its integer variables, in "
    "binary format to the file name set by 'modelFile' for future use by "
    "readModel. SOS sets and lot sizes are not saved. To save the problem "
    "after presolve, use writePresolvedModel.",
    CoinParam::displayPriorityHigh);

  // For backward compatibility
  parameters_[CbcParam::WRITEMODEL_OLD]->setup(
    "saveM!odel", "save model to binary file (synonym for writeModel)",
    "This will write the problem as given, with its integer variables, in "
    "binary format to the file name set by 'modelFile' for future use by "
    "readModel.",
    CoinParam::displayPriorityNone);

  parameters_[CbcParam::WRITEPRESOLVEDMODEL]->setup(
    "writePre!solvedModel", "save presolved model to binary file",
    "This will presolve the problem with Clp's presolve, keeping its integer "
    "variables, and write the presolved problem in binary format to the file "
    "name set by 'modelFile' for future use by readModel. 'presolve' and "
    "'passPresolve' set the number of passes. With presolve off, or if the "
    "problem has SOS sets or lot sizes, the problem is saved as given. This "
    "is not Cbc's preprocessing: 'preprocess save' writes the preprocessed "
    "problem to presolved.mps.",
    CoinParam::displayPriorityHigh);

  parameters_[CbcParam::WRITENEXTSOL]->setup(
    "nextB!estSolution", "Prints next best saved solution to file",
    "To write best solution, just use writeSolution.  This prints next best "
    "(if exists) and then deletes it. This will write a primitive solution "
    "file to the file name set by 'nextBestSolutionFile'. The amount of "
    "output can be varied using 'printingOptions' or 'printMask'.");

  parameters_[CbcParam::WRITESOL]->setup(
    "writeS!olution", "writes solution to file (or stdout)",
    "This will write a primitive solution file to the file set by "
    "'solFile'. The amount of output can be varied using "
    "'printingOptions' or 'printMask'. The file name 'stdout' "
    "prints the solution instead, and 'stderr' prints it to standard error.",
    CoinParam::displayPriorityHigh);

  parameters_[CbcParam::WRITESTATS]->setup(
    "writeStat!istics", "writes collected statistics to CSV file",
    "This writes the statistics gathered so far to the file designated by "
    "csvStatistics (default 'stats.csv'). If no file name is supplied when "
    "the command is run, the previous CSV statistics file name is used. "
    "Among the columns, objective is the best solution's objective, bound "
    "the best possible objective at the end of the search (empty if none "
    "is known), continuous the LP relaxation's objective and tightened the "
    "objective after the root node's cuts.",
    CoinParam::displayPriorityHigh);

  parameters_[CbcParam::WRITEFEATURES]->setup(
    "writeFeat!ures", "writes instance features to CSV file",
    "This extracts all OsiFeatures from the current MIP instance and appends "
    "them as a single row to the file designated by csvFeatures (default "
    "'features.csv'). If no file name is supplied the previous value is used. "
    "The header row is written automatically when the file is new or empty. "
    "A total of 211 numeric features are extracted, covering:\n"
    "  - Problem size: number of columns (variables) and rows (constraints),\n"
    "    non-zeros, matrix density, columns-per-row ratio.\n"
    "  - Variable types: counts and percentages of binary, general integer\n"
    "    and continuous variables; unbounded variables.\n"
    "  - Constraint classes: partitioning, packing, covering, cardinality,\n"
    "    knapsack, integer knapsack, invariant knapsack, singleton, aggregation,\n"
    "    precedence, variable-bound, bin-packing and hub-implication rows.\n"
    "  - Objective and matrix statistics: min/max/mean/std-dev of non-zero\n"
    "    coefficients, objective coefficients and right-hand-side values;\n"
    "    column non-zero distribution (fraction of columns with >= k non-zeros\n"
    "    for k = 1, 2, 4, ..., 4096).\n"
    "All features are computed in O(nz) time.",
    CoinParam::displayPriorityHigh);

  parameters_[CbcParam::BOUNDPROP]->setup(
    "doBoundProp!agation",
    "Run bound propagation on the loaded model",
    "Immediately runs bound propagation on the currently loaded "
    "model, applying bound tightenings to the problem in place. "
    "The aggression level is controlled by boundPropLevel. "
    "After running, use writeModel to save the tightened problem.",
    CoinParam::displayPriorityHigh);

  parameters_[CbcParam::CLIQUESTRENGTHEN]->setup(
    "doClique!Strengthening",
    "Run clique strengthening on the loaded model",
    "Immediately builds the conflict graph of the currently loaded "
    "model and strengthens set-packing/partitioning cliques against "
    "it (extending/dominating constraints) in place, without "
    "resolving the LP afterwards. Previously only reachable "
    "indirectly through -solve's automatic preRootLPStrenghtening "
    "phase; exposed here so it can be triggered manually, mirroring "
    "doBoundPropagation. After running, use writeModel to save the "
    "strengthened problem.",
    CoinParam::displayPriorityHigh);

  parameters_[CbcParam::STRENGTHENMODEL]->setup(
    "doStrengthening",
    "Apply pre-root strengthening without solving an LP",
    "Applies the enabled bound propagation, clique strengthening, coefficient "
    "strengthening, pre-root knapsack cuts and row reductions in place. "
    "Rows may be deleted or merged; column indices are preserved. "
    "No LP is solved. The individual steps are controlled by their usual "
    "parameters; preRootLPStrenghtening controls only automatic strengthening "
    "during solve.",
    CoinParam::displayPriorityHigh);

  parameters_[CbcParam::RUNSPPGRASP]->setup(
    "doSppGrasp",
    "Run SppGrasp without solving an LP",
    "Runs SppGrasp on the current model and keeps any validated improving "
    "integer solution as an incumbent for a later solve. This does not prove "
    "optimality. Configure its effort with sppGraspIterations, sppGraspWork, "
    "sppGraspNoImprove and sppGraspTime; use threads and sppGraspThreads "
    "for parallel restarts.",
    CoinParam::displayPriorityHigh);

  parameters_[CbcParam::CHECKSOLUTION]->setup(
    "checkSol!ution",
    "Check LP/MIP solution feasibility and write validation report",
    "Recomputes, on the unscaled model and without modifying the solver, "
    "row activities, row/column bound violations and (for continuous "
    "solutions) reduced-cost sign/complementarity violations, and writes "
    "a machine-readable report to the specified file (default "
    "'sol_validation.txt'). Violations are judged relative to the "
    "magnitude of the bounds/terms they are computed from, so rounding "
    "noise on badly scaled models is not reported. Reports lp_feasible, "
    "lp_optimal (continuous only), largest (relative and absolute)/sum/"
    "count of primal and dual violations, the recomputed objective vs the "
    "solver's, and the constraints/variables with the largest violations.",
    CoinParam::displayPriorityHigh);

  parameters_[CbcParam::DUMPPARAMS]->setup(
    "dumpParam!eters",
    "Dump all parameter metadata as JSON to stdout",
    "Writes a JSON array with every parameter's name, topic, type, "
    "short help, long help, keywords, range, and default value. "
    "Useful for generating documentation (man pages, LaTeX references).",
    CoinParam::displayPriorityNone);

  // For backward compatibility
  parameters_[CbcParam::WRITESOL_OLD]->setup(
    "solu!tion", "writes solution to file (or stdout) (synonym for "
                 "writeSolution).",
    "This will write a primitive solution file to the file set by "
    "'solFile'. The amount of output can be varied using "
    "'printingOptions' or 'printMask'. The file name 'stdout' "
    "prints the solution instead, and 'stderr' prints it to standard error.",
    CoinParam::displayPriorityHigh);

  parameters_[CbcParam::WRITESOLBINARY]->setup(
    "writeSolB!inary", "writes solution to file in binary format",
    "This will write a binary solution file to the file set by "
    "'solBinaryFile'. To read the file use fread(int) twice to pick up "
    "number of rows and columns, then fread(double) to pick up objective "
    "value, then pick up row activities, row duals, column activities and "
    "reduced costs - see bottom of ClpParamUtils.cpp for code that reads or "
    "writes file. If name contains '_fix_read_', then does not write but "
    "reads and will fix all variables",
    CoinParam::displayPriorityHigh);

  // For backward compatibility
  parameters_[CbcParam::WRITESOLBINARY_OLD]->setup(
    "saveS!olution", "writes solution to file in binary format (synonym for "
                     "writeSolBinary",
    "This will write a binary solution file to the file set by "
    "'solBinaryFile'. To read the file use fread(int) twice to pick up "
    "number of rows and columns, then fread(double) to pick up objective "
    "value, then pick up row activities, row duals, column activities and "
    "reduced costs - see bottom of ClpParamUtils.cpp for code that reads or "
    "writes file. If name contains '_fix_read_', then does not write but "
    "reads and will fix all variables",
    CoinParam::displayPriorityNone);
}

// ###########################################################################
// ###########################################################################

void CbcParameters::addCbcSolverDirParams()
{

  for (int code = CbcParam::FIRSTDIRECTORYPARAM + 1;
    code < CbcParam::LASTDIRECTORYPARAM; code++) {
    getParam(code)->setType(CoinParam::paramDir);
  }

  parameters_[CbcParam::DIRECTORY]->setup(
    "directory", "Set Default directory for import etc.",
    "This sets the directory which import, export, saveModel, restoreModel "
    "etc. will use. It is initialized to the current directory.");
  parameters_[CbcParam::DIRECTORY]->setPushFunc(CbcParamUtils::pushCbcSolverStrParam);

  parameters_[CbcParam::DIRNETLIB]->setup(
    "dirNetlib", "Set directory where the netlib problems are.",
    "This sets the directory where the netlib problems reside. One can get "
    "the netlib problems from COIN-OR or from the main netlib site. This "
    "parameter is used only when -netlib is passed to cbc. cbc will pick up "
    "the netlib problems from this directory. If cbc is built without zlib "
    "support then the problems must be uncompressed.",
    CoinParam::displayPriorityLow);

  parameters_[CbcParam::SPPGRASPSTAGEFIRSTPERCENT]->setup(
    "sppGraspStageFirstPercent",
    "Share of sppGraspWork allocated to the initial staged pass",
    1, 99,
    "Used by spp-fpump-short and spp-fpump-staged. The staged mode makes "
    "the remaining work budget available to one post-cuts SppGrasp pass.",
    CoinParam::displayPriorityLow);
  parameters_[CbcParam::DIRNETLIB]->setPushFunc(CbcParamUtils::pushCbcSolverStrParam);

  parameters_[CbcParam::DIRSAMPLE]->setup(
    "dirSample", "Set directory where the COIN-OR sample problems are.",
    "This sets the directory where the COIN-OR sample problems reside. It is "
    "used only when -unitTest is passed to cbc without -dirMiplib. cbc will "
    "pick up the test problems from this directory.",
    CoinParam::displayPriorityLow);
  parameters_[CbcParam::DIRSAMPLE]->setPushFunc(CbcParamUtils::pushCbcSolverStrParam);

  parameters_[CbcParam::DIRMIPLIB]->setup(
    "dirMiplib", "Set directory where the MIPLIB 3 problems are.",
    "This sets the directory where the MIPLIB 3 problems reside (for "
    "example, the Data/miplib3 project from COIN-OR). It is used only when "
    "-unitTest is passed to cbc. cbc will pick up the problems from this "
    "directory. If cbc is built without zlib support then the problems must "
    "be uncompressed.",
    CoinParam::displayPriorityLow);
  parameters_[CbcParam::DIRMIPLIB]->setPushFunc(CbcParamUtils::pushCbcSolverStrParam);
}

// ###########################################################################
// ###########################################################################

void CbcParameters::addCbcSolverFileParams()
{

  for (int code = CbcParam::FIRSTFILEPARAM + 1;
    code < CbcParam::LASTFILEPARAM; code++) {
    getParam(code)->setType(CoinParam::paramFile);
  }

  parameters_[CbcParam::CSVFEATURESFILE]->setup(
    "csvFeat!ures", "sets file name for writing out instance features",
    "Sets the file name used by writeFeatures. If name is not specified "
    "the previous value is used. Initialized to 'features.csv'. "
    "The header row listing all 211 feature names is written automatically "
    "when the file is new or empty; subsequent calls append a new row.",
    CoinParam::displayPriorityLow);

  parameters_[CbcParam::CSVSTATSFILE]->setup(
    "csv!Statistics", "sets file name for writing out statistics",
    "This sets the file that writeStatistics appends statistics to. "
    "Once a solve has finished, it also appends them itself, as in 2.10: "
    "'cbc model.mps -solve -csvStatistics r.csv' and "
    "'cbc model.mps -csvStatistics r.csv -solve -writeStatistics' each "
    "write one line (use one or the other, not both after the solve). "
    "If name is not specified, the previous value will be used. "
    "This is initialized to 'stats.csv'. "
    "A header line is added if the file does not exist yet.",
    CoinParam::displayPriorityLow);

  parameters_[CbcParam::PROGRESSCSVFILE]->setup(
    "progressCsv", "writes the primal/dual bound evolution to a CSV file",
    "Writes a CSV with columns time,primal,dual,source,nodes: one row per "
    "new incumbent (source = the heuristic that found it, or 'tree') and one "
    "row per tree progress line (source = 'bound'). Times are seconds since "
    "the start of the branch-and-bound model, values are those of the "
    "preprocessed problem. Used by test/cbc_pdi.py for exact "
    "primal-dual integral computation. Empty (default) disables it.",
    CoinParam::displayPriorityLow);

  parameters_[CbcParam::DEBUGFILE]->setup(
    "debugF!ile", "sets name of file to read/write valid solution from/to",
    "This will read a solution file from the given file name.  It will use "
    "the default directory given by 'directory'.  If no name is specified, "
    "previous value will be used.  This is initialized to '', i.e. it must "
    "be set.\n\nIf set to 'create' it will create a file called debug.file "
    "after B&C search; if set to 'createAfterPre' it will create the file "
    "before undoing preprocessing.\n\nThe idea is that if you suspect a bad "
    "cut generator and you did not use preprocessing you can do a good run "
    "with debug set to 'create' and then switch on the cuts you suspect and "
    "re-run with debug set to 'debug.file'  Similarly if you do use "
    "preprocessing, but use 'createAfterPre'.  The 'create' case has the "
    "same effect as saveSolution.",
    CoinParam::displayPriorityNone);

  parameters_[CbcParam::EXPORTFILE]->setup(
    "exportF!ile", "sets name for file to export model to",
    "This will set the name of the model will be written to and read from. "
    "This is initialized to 'export.mps'. ",
    CoinParam::displayPriorityHigh);

  parameters_[CbcParam::IMPORTFILE]->setup(
    "importF!ile", "sets name for file to import model from",
    "This will set the name of the model to be read in with the import "
    "command. This is initialized to 'import.mps'",
    CoinParam::displayPriorityHigh);

  parameters_[CbcParam::GMPLSOLFILE]->setup(
    "gmplSolutionF!ile", "sets name for file to store GMPL solution in",
    "This will set the name the GMPL solution will be written to and read from. "
    "This is initialized to 'gmpl.sol'. ",
    CoinParam::displayPriorityHigh);

  parameters_[CbcParam::MIPSTARTFILE]->setup(
    "mipReadF!ile", "sets name for file to read mip start from",
    "This will set the name the model will be written to and read from. "
    "This is initialized to 'prob.mod'. ",
    CoinParam::displayPriorityHigh);

  parameters_[CbcParam::MODELFILE]->setup(
    "modelF!ile", "sets name for file to store model in",
    "This will set the name the model will be written to and read from. "
    "This is initialized to 'prob.mod'. ",
    CoinParam::displayPriorityHigh);

  parameters_[CbcParam::NEXTSOLFILE]->setup(
    "nextSolutionF!ile", "sets name for file to store suboptimal solutions "
                         "in",
    "This will set the name solutions will be written to and read "
    "from. This is initialized to 'next.sol'. ",
    CoinParam::displayPriorityHigh);

  parameters_[CbcParam::PRIORITYFILE]->setup(
    "priorityF!ile", "Name of file to import priorities from",
    "Priorities will be read from the given file name.  It "
    "will use the default directory given by 'directory'. "
    "The default name is priorities.txt and it cannot be a compressed file."
    "File is in csv format with allowed headings - name, number, priority, "
    "direction, up, down, solution.  Exactly one of name and number must be "
    "given.");

  parameters_[CbcParam::SOLUTIONBINARYFILE]->setup(
    "solBinaryF!ile",
    "sets name for file to store solution in binary format",
    "This will set the name the solution will be saved to and read from. "
    "By default, binary solutions are written to 'solution.file'."
    "use printSolution.",
    CoinParam::displayPriorityHigh);

  parameters_[CbcParam::SOLUTIONFILE]->setup(
    "solF!ile", "sets name for file to store solution in",
    "This will set the name the solution will be saved to and read from. "
    "By default, solutions are written to 'opt.sol'. To print to stdout, "
    "use printSolution.",
    CoinParam::displayPriorityHigh);
}

// ###########################################################################
// ###########################################################################

void CbcParameters::addCbcSolverStrParams()
{

  for (int code = CbcParam::FIRSTSTRINGPARAM + 1;
    code < CbcParam::LASTSTRINGPARAM; code++) {
    getParam(code)->setType(CoinParam::paramStr);
  }

  parameters_[CbcParam::CUTSWITCHOFF]->setup(
    "cutSw!itchOff", "When a cut generator is switched off for the whole solve",
    "A generator in ifmove or root mode (or with a limited number of "
    "tries) is given a threshold N. If N > 0, it is switched off for the "
    "rest of the solve when its first root call adds fewer than N cuts; "
    "an ifmove generator with N > 0 is also switched off after the root "
    "cut loop if the root objective moved by less than 0.5%. N = 0 never "
    "switches it off this way, and -1 or -2 give its cut count a weight "
    "of 2 or 5 when the root decides whether to keep it. Generators in "
    "on or forceOn mode are not affected, and other rules can still "
    "switch a generator off (e.g. an ifmove generator none of whose root "
    "cuts is short). "
    "The value is a comma-separated list: an item VALUE applies to every "
    "generator, and NAME:VALUE to one, where NAME is the generator's cut "
    "option without \"Cuts\" (probing, gomory, lagomory, knapsack, "
    "reduceAndSplit, reduce2AndSplit, GMI, clique, oddWheel, "
    "impliedClique, mixedIntegerRounding, flowCover, twoMir, latwomir, "
    "liftAndProject, residualCapacity, zeroHalf). VALUE is an integer "
    ">= -2 or auto. NAME:VALUE items take precedence over a VALUE item. "
    "The default, auto, keeps each generator's built-in value: 1 for "
    "latwomir, reduceAndSplit, reduce2AndSplit, liftAndProject and "
    "residualCapacity, 2 for zeroHalf, -2 for knapsack and 0 for the "
    "rest. Examples: 'twoMir:1', '0' (never), '0,zeroHalf:2'. The values "
    "in effect are logged.");

  parameters_[CbcParam::PRINTMASK]->setup(
    "printM!ask", "Control printing of solution with a regular expression",
    "If set then only those names which match mask are printed in a "
    "solution. '?' matches any character and '*' matches any set of "
    "characters.  The default is '' (unset) so all variables are printed. "
    "This is only active if model has names.");
  parameters_[CbcParam::PRINTMASK]->setPushFunc(CbcParamUtils::doPrintMaskParam);

  parameters_[CbcParam::MAXMEMORY]->setup(
    "maxMem!ory", "Maximum amount of memory to use during branch and bound",
    "This limits the resident memory this process may use once branch and "
    "bound has started; the search is stopped (much like hitting the node "
    "or time limit) if a periodic check finds it exceeded. Memory use can "
    "exceed the limit between checks. It is not checked outside of branch "
    "and bound (e.g. during preprocessing or the initial LP solve). "
    "Accepts a plain number of bytes, or a number followed by a unit "
    "suffix: b (bytes, the default), k or kb (KiB), m or mb (MiB), g or "
    "gb (GiB), t or tb (TiB) -- e.g. '10gb' or '500m'. The keywords "
    "'unlimited', 'off' and 'none' disable the check, and 'all' explicitly "
    "requests the default of using all installed physical memory as the "
    "limit. By default, the limit is the total physical memory installed "
    "on the machine (i.e. 'all the memory'), if it can be determined; "
    "otherwise the check is disabled by default.");
  parameters_[CbcParam::MAXMEMORY]->setPushFunc(CbcParamUtils::pushCbcModelMaxMemoryParam);

  parameters_[CbcParam::OUTPUTPRECISION]->setup(
    "precision!Output", "Handle format precision with string print mask",
    "Precision: %.nf -> n digits after decimal; %.ng -> n significant digits; "
    "Width: %mw -> minimum field width, padded with spaces by default. "
    "Remember the f or g at end as %18.5 by itself gives garbage.");
  parameters_[CbcParam::OUTPUTPRECISION]->setPushFunc(CbcParamUtils::doOutputPrecisionParam);

  parameters_[CbcParam::PUMPROOTPLACES]->setup(
    "pumpRootPlaces",
    "Root moments at which Feasibility Pump is allowed to run",
    "A string of single-letter codes for which root-processing moments "
    "Feasibility Pump may run at: 'L' pre-processed LP solution, before "
    "any cuts (the historical default); 'C' after root cut generation is "
    "finished; 'c' an intermediate round of cut generation. Combine "
    "letters to allow more than one, e.g. 'LC' to try both before and "
    "after cuts. Default is '' (unset), which reproduces the classic "
    "behavior controlled by pumpTune/moreTune's cryptic numeric "
    "encoding (root-before-cuts only, unless moreTune's '/1000' digit "
    "says otherwise). The experimental SppGrasp root-sequence modes "
    "select 'LC' automatically unless this option is explicitly set, so "
    "an ordered FPump attempt can run after an incumbent exists; ordinary "
    "heuristic scheduling is unchanged. Setting this option takes over "
    "root placement entirely, instead of pumpTune/moreTune.",
    CoinParam::displayPriorityLow);

  parameters_[CbcParam::JUMPROOTPLACES]->setup(
    "jumpRootPlaces",
    "Root moments at which Feasibility Jump is allowed to run",
    "A string of single-letter codes for which root-processing moments "
    "Feasibility Jump may run at: 'L' pre-processed LP solution, before "
    "any cuts; 'C' after root cut generation is finished (the historical "
    "default for standalone FJ). Combine letters to allow more than one, "
    "e.g. 'LC'. Default is '' (unset), which reproduces the classic "
    "behavior. Does not affect FJ's tree-node execution "
    "(feasibilityJumpDepth) or its use as Feasibility Pump's "
    "failure-recovery fallback (feasibilityJumpAfterFPump).",
    CoinParam::displayPriorityLow);

  parameters_[CbcParam::KERNELPUMPROOTPLACES]->setup(
    "kernelPumpRootPlaces",
    "Root moments at which the Kernel Pump runs",
    "A string of single-letter codes: 'L' pre-processed LP solution, before "
    "any cuts (default); 'c' between cut rounds; 'C' after root cut "
    "generation. Each listed moment runs the heuristic at most once, e.g. "
    "'LC'. Running in the tree is controlled by kernelPumpSchedule. See "
    "also kernelPumpOrder for the position relative to Feasibility Pump.",
    CoinParam::displayPriorityLow);
}
// ###########################################################################
// ###########################################################################

void CbcParameters::addCbcSolverKwdParams()
{
  parameters_[CbcParam::KERNELPUMPOBJECTIVE]->setup(
    "kernelPumpObjective", "Objective of the Kernel Pump LPs",
    "minBinaries (default): minimise the sum of the binary variables; "
    "maxBinaries: maximise it; original: the problem's objective.",
    CoinParam::displayPriorityLow);
  parameters_[CbcParam::KERNELPUMPOBJECTIVE]->appendKwd("original", 0);
  parameters_[CbcParam::KERNELPUMPOBJECTIVE]->appendKwd("minBinaries", 1);
  parameters_[CbcParam::KERNELPUMPOBJECTIVE]->appendKwd("maxBinaries", 2);

  parameters_[CbcParam::KERNELPUMPORDER]->setup(
    "kernelPumpOrder", "Kernel Pump position relative to Feasibility Pump",
    "before (default): the Kernel Pump is tried first; after: Feasibility "
    "Pump is tried first. With kernelPumpOnlyNoSol on, the second one is "
    "only tried if the first found no solution.",
    CoinParam::displayPriorityLow);
  parameters_[CbcParam::KERNELPUMPORDER]->appendKwd("before", 0);
  parameters_[CbcParam::KERNELPUMPORDER]->appendKwd("after", 1);
  for (int code = CbcParam::FIRSTKWDPARAM + 1;
    code < CbcParam::LASTKWDPARAM; code++) {
    getParam(code)->setPushFunc(CbcParamUtils::pushCbcSolverKwdParam);
    getParam(code)->setType(CoinParam::paramKwd);
  }

  // Heuristic invocation control: see CBC_HEUR_CONTROL_LIST and
  // CbcHeuristicControl. All of these default to `auto`, which keeps the
  // heuristic's built-in setting.
#define CBC_HC_KWD_SETUP(ID, N)                                                                                           \
  parameters_[CbcParam::HC_##ID##_SCHEDULE]->setup(N "Schedule",                                                          \
    "When the " N " heuristic is attempted in the tree",                                                                  \
    "auto: the heuristic's built-in schedule (default).\n"                                                                \
    "  legacy:    the heuristic's historical node-count gating.\n"                                                        \
    "  depth:     only at depths that are a multiple of " N "Every.\n"                                                    \
    "  nodes:     once every " N "Every nodes.\n"                                                                         \
    "  noimprove: every " N "Every nodes, and straight after each new incumbent.\n"                                       \
    "Back-off (" N "Decay, " N "Window, " N "MinSuccess), " N "MaxFail and " N "TimeShare apply on top of any schedule.", \
    CoinParam::displayPriorityLow);                                                                                       \
  parameters_[CbcParam::HC_##ID##_SCHEDULE]->appendKwd("auto", 0);                                                        \
  parameters_[CbcParam::HC_##ID##_SCHEDULE]->appendKwd("legacy", 1);                                                      \
  parameters_[CbcParam::HC_##ID##_SCHEDULE]->appendKwd("depth", 2);                                                       \
  parameters_[CbcParam::HC_##ID##_SCHEDULE]->appendKwd("nodes", 3);                                                       \
  parameters_[CbcParam::HC_##ID##_SCHEDULE]->appendKwd("noimprove", 4);                                                   \
  parameters_[CbcParam::HC_##ID##_SCHEDULE]->setDefault("auto");                                                          \
  parameters_[CbcParam::HC_##ID##_SCHEDULE]->setTopic("Heuristics");
  CBC_HEUR_CONTROL_LIST(CBC_HC_KWD_SETUP)

  parameters_[CbcParam::COMMANDPRINTLEVEL]->setup(
    "allC!ommands", "What priority level of commands to print",
    "For the sake of your sanity, only the more useful and simple commands "
    "are printed out on ?.",
    CoinParam::displayPriorityNone);
  parameters_[CbcParam::COMMANDPRINTLEVEL]->appendKwd("all", CbcParameters::displayHigh);
  parameters_[CbcParam::COMMANDPRINTLEVEL]->appendKwd("more", CbcParameters::displayAll);
  parameters_[CbcParam::COMMANDPRINTLEVEL]->appendKwd("important", CbcParameters::displayLowHigh);

  parameters_[CbcParam::CLQSTRENGTHENING]->setup(
    "clqstr!engthen",
    "Whether and when to perform Clique Strengthening preprocessing routine", "");
  parameters_[CbcParam::CLQSTRENGTHENING]->appendKwd("after", CbcParameters::ClqStrAfter);
  parameters_[CbcParam::CLQSTRENGTHENING]->appendKwd("off", CbcParameters::ClqStrOff);
  parameters_[CbcParam::CLQSTRENGTHENING]->appendKwd("before", CbcParameters::ClqStrBefore);
  parameters_[CbcParam::CLQSTRENGTHENING]->appendKwd("both", CbcParameters::ClqStrBoth);

  parameters_[CbcParam::BRANCHPRIORITY]->setup(
    "branch!Priorities", "What rule (if any) to use in prioritizing variables for branching",
    "What rule (if any) to use in prioritizing variables for branching\n"
    " - 'priorities' assigns highest priority to variables with largest absolute cost.\n"
    "                This primitive strategy can be surprisingly effective. \n"
    " - 'columnorder' assigns the priorities with respect to the column ordering.\n"
    " - '01first' ('01last') gives highest priority to binary variables.\n"
    " - 'length' assigns high priority to variables that occur in many constraints.\n");
  parameters_[CbcParam::BRANCHPRIORITY]->appendKwd("off", CbcParameters::BPOff);
  parameters_[CbcParam::BRANCHPRIORITY]->appendKwd("pri!orities", CbcParameters::BPCost);
  parameters_[CbcParam::BRANCHPRIORITY]->appendKwd("column!Order", CbcParameters::BPOrder);
  parameters_[CbcParam::BRANCHPRIORITY]->appendKwd("01f!irst?", CbcParameters::BPBinaryFirst);
  parameters_[CbcParam::BRANCHPRIORITY]->appendKwd("01l!ast?", CbcParameters::BPBinaryLast);
  parameters_[CbcParam::BRANCHPRIORITY]->appendKwd("length!?", CbcParameters::BPLength);
  parameters_[CbcParam::BRANCHPRIORITY]->appendKwd("singletons", CbcParameters::BPSingleton);
  parameters_[CbcParam::BRANCHPRIORITY]->appendKwd("nonzero", CbcParameters::BPNonzero);
  parameters_[CbcParam::BRANCHPRIORITY]->appendKwd("general!Force?", CbcParameters::BPGeneral);

  parameters_[CbcParam::CHECKTIMEFREQ]->setup(
    "check!timeFrequency", "How often to check time for stopping",
    "Checking the time costs more than one might think. "
    "In cbc one does not normally need to stop after generating a "
    "cut or doing an iteration. So less checks less often and often is more "
    "likely to check every iteration.");
  parameters_[CbcParam::CHECKTIMEFREQ]->appendKwd("less", CbcParameters::CHECKless);
  parameters_[CbcParam::CHECKTIMEFREQ]->appendKwd("often", CbcParameters::CHECKmore);

  parameters_[CbcParam::CUTOFFCONSTRAINT]->setup(
    "constraint!fromCutoff", "Whether to use cutoff as constraint",
    "For some problems, cut generators and general branching work better if "
    "the problem would be infeasible if the cost is too high. "
    "If this option is enabled, the objective function is added as a "
    "constraint which right hand side is set to the current cutoff value "
    "(objective value of best known solution)");
  parameters_[CbcParam::CUTOFFCONSTRAINT]->appendKwd("off", CbcParameters::COOff);
  parameters_[CbcParam::CUTOFFCONSTRAINT]->appendKwd("on", CbcParameters::COOn);
  parameters_[CbcParam::CUTOFFCONSTRAINT]->appendKwd("variable", CbcParameters::COVariable);
  parameters_[CbcParam::CUTOFFCONSTRAINT]->appendKwd("forcevariable", CbcParameters::COForceVariable);
  parameters_[CbcParam::CUTOFFCONSTRAINT]->appendKwd("conflict", CbcParameters::COConflict);

  parameters_[CbcParam::INTPRINT]->setup(
    "printi!ngOptions", "Print options",
    "This changes the amount and format of printing a solution:\n normal - "
    "nonzero column variables \ninteger - nonzero integer column variables\n "
    "special - in format suitable for OsiRowCutDebugger\n rows - nonzero "
    "column variables and row activities\n all - all column variables and "
    "row activities.\n\n For non-integer problems 'integer' and 'special' "
    "act like 'normal'.  Also see printMask for controlling output.");
  parameters_[CbcParam::INTPRINT]->appendKwd("normal", CbcParameters::PMNormal);
  parameters_[CbcParam::INTPRINT]->appendKwd("integer", CbcParameters::PMInteger);
  parameters_[CbcParam::INTPRINT]->appendKwd("special", CbcParameters::PMSpecial);
  parameters_[CbcParam::INTPRINT]->appendKwd("rows", CbcParameters::PMRows);
  parameters_[CbcParam::INTPRINT]->appendKwd("all", CbcParameters::PMAll);
  parameters_[CbcParam::INTPRINT]->appendKwd("csv", CbcParameters::PMCsv);
  parameters_[CbcParam::INTPRINT]->appendKwd("bound!ranging", CbcParameters::PMBoundRanging);
  parameters_[CbcParam::INTPRINT]->appendKwd("rhs!ranging", CbcParameters::PMRhsRanging);
  parameters_[CbcParam::INTPRINT]->appendKwd("objective!ranging",
    CbcParameters::PMObjectiveRanging);
  parameters_[CbcParam::INTPRINT]->appendKwd("stats", CbcParameters::PMStats);
  parameters_[CbcParam::INTPRINT]->appendKwd("boundsint", CbcParameters::PMBoundsInt);
  parameters_[CbcParam::INTPRINT]->appendKwd("boundsall", CbcParameters::PMBoundsAll);
  parameters_[CbcParam::INTPRINT]->appendKwd("fixint", CbcParameters::PMFixInt);
  parameters_[CbcParam::INTPRINT]->appendKwd("fixall", CbcParameters::PMFixAll);
  parameters_[CbcParam::INTPRINT]->appendKwd("allcsv", CbcParameters::PMAllCsv);

  parameters_[CbcParam::NODESTRATEGY]->setup(
    "node!Strategy",
    "What strategy to use to select the next node from the branch and cut "
    "tree",
    "Normally before a feasible solution is found, CBC will choose a node "
    "with fewest infeasibilities. Alternatively, one may choose tree-depth "
    "as the criterion. This requires the minimal amount of memory, but may "
    "take a long time to find the best solution. Additionally, one may "
    "specify whether up or down branches must be selected first (the up-down "
    "choice will carry on after a first solution has been bound). The choice "
    "'hybrid' does breadth first on small depth nodes and then switches to "
    "'fewest'.");
  parameters_[CbcParam::NODESTRATEGY]->appendKwd("hybrid", CbcParameters::NSHybrid);
  parameters_[CbcParam::NODESTRATEGY]->appendKwd("fewest", CbcParameters::NSFewest);
  parameters_[CbcParam::NODESTRATEGY]->appendKwd("depth", CbcParameters::NSDepth);
  parameters_[CbcParam::NODESTRATEGY]->appendKwd("upfewest", CbcParameters::NSUpFewest);
  parameters_[CbcParam::NODESTRATEGY]->appendKwd("updepth", CbcParameters::NSUpDepth);
  parameters_[CbcParam::NODESTRATEGY]->appendKwd("downfewest", CbcParameters::NSDownFewest);
  parameters_[CbcParam::NODESTRATEGY]->appendKwd("downdepth", CbcParameters::NSDownDepth);

  parameters_[CbcParam::ORBITAL]->setup(
    "Orbit!alBranching", "Whether to try orbital branching",
    "This switches on Orbital branching. Value 'on' just adds orbital, "
    "'strong' tries extra fixing in strong branching."
    "'cuts' just adds global cuts to break symmetry."
    "'lightweight' is as on where computation seems cheap");
  parameters_[CbcParam::ORBITAL]->appendKwd("off", CbcParameters::OBOff);
  parameters_[CbcParam::ORBITAL]->appendKwd("slowish", CbcParameters::OBSlowish);
  parameters_[CbcParam::ORBITAL]->appendKwd("strong", CbcParameters::OBStrong);
  parameters_[CbcParam::ORBITAL]->appendKwd("force", CbcParameters::OBForce);
  parameters_[CbcParam::ORBITAL]->appendKwd("simple", CbcParameters::OBSimple);
  parameters_[CbcParam::ORBITAL]->appendKwd("on", CbcParameters::OBOn);
  parameters_[CbcParam::ORBITAL]->appendKwd("lightweight", CbcParameters::OBLightweight);
  parameters_[CbcParam::ORBITAL]->appendKwd("moreprinting", CbcParameters::OBMorePrinting);
  parameters_[CbcParam::ORBITAL]->appendKwd("cuts", CbcParameters::OBCuts);
  parameters_[CbcParam::ORBITAL]->appendKwd("cutslight", CbcParameters::OBCutsLight);

  parameters_[CbcParam::PREPROCESS]->setup(
    "preprocess", "Whether to use integer preprocessing",
    "This tries to reduce size of the model in a similar way to presolve and "
    "it also tries to strengthen the model. This can be very useful and is "
    "worth trying.  save option saves on file presolved.mps.  equal will "
    "turn <= cliques into ==.  sos will create sos sets if all 0-1 in sets "
    "(well one extra is allowed) and no overlaps.  trysos is same but allows "
    "any number extra. equalall will turn all valid inequalities into "
    "equalities with integer slacks. strategy is as on but uses "
    "CbcStrategy.");
  parameters_[CbcParam::PREPROCESS]->appendKwd("off", CbcParameters::IPPOff);
  parameters_[CbcParam::PREPROCESS]->appendKwd("on", CbcParameters::IPPOn);
  parameters_[CbcParam::PREPROCESS]->appendKwd("save", CbcParameters::IPPSave);
  parameters_[CbcParam::PREPROCESS]->appendKwd("equal", CbcParameters::IPPEqual);
  parameters_[CbcParam::PREPROCESS]->appendKwd("sos", CbcParameters::IPPSOS);
  parameters_[CbcParam::PREPROCESS]->appendKwd("trysos", CbcParameters::IPPTrySOS);
  parameters_[CbcParam::PREPROCESS]->appendKwd("equalall", CbcParameters::IPPEqualAll);
  parameters_[CbcParam::PREPROCESS]->appendKwd("strategy", CbcParameters::IPPStrategy);
  parameters_[CbcParam::PREPROCESS]->appendKwd("aggregate", CbcParameters::IPPAggregate);
  parameters_[CbcParam::PREPROCESS]->appendKwd("forcesos", CbcParameters::IPPForceSOS);
#if CBC_USE_PAPILO
  parameters_[CbcParam::PREPROCESS]->appendKwd("papilob!egin", CbcParameters::IPPPapilo);
  parameters_[CbcParam::PREPROCESS]->appendKwd("papilo2b!egin", CbcParameters::IPPPapilo2);
  parameters_[CbcParam::PREPROCESS]->appendKwd("papilo", CbcParameters::IPPPapiloEnd);
  parameters_[CbcParam::PREPROCESS]->appendKwd("papilo2", CbcParameters::IPPPapilo2End);
#endif
  parameters_[CbcParam::PREPROCESS]->appendKwd("stop!aftersaving", CbcParameters::IPPStopAfterSaving);
  parameters_[CbcParam::PREPROCESS]->appendKwd("equalallstop", CbcParameters::IPPEqualAllStop);
#if CBC_USE_PAPILO
  parameters_[CbcParam::PREPROCESS]->appendKwd("papilobeginstop", CbcParameters::IPPPapiloStop);
  parameters_[CbcParam::PREPROCESS]->appendKwd("papilo2beginstop", CbcParameters::IPPPapilo2Stop);
  parameters_[CbcParam::PREPROCESS]->appendKwd("papilostop", CbcParameters::IPPPapiloStopEnd);
  parameters_[CbcParam::PREPROCESS]->appendKwd("papilo2stop", CbcParameters::IPPPapilo2StopEnd);
#endif
  parameters_[CbcParam::SOSPRIORITIZE]->setup(
    "sosP!rioritize", "How to deal with SOS priorities",
    "This sets priorities for SOS.  Values 'high' and 'low' just set a "
    "priority relative to the for integer variables.  Value 'orderhigh' "
    "gives first highest priority to the first SOS and integer variables a "
    "low priority.  Value 'orderlow' gives integer variables a high priority "
    "then SOS in order.");
  parameters_[CbcParam::SOSPRIORITIZE]->appendKwd("off", CbcParameters::SOSOff);
  parameters_[CbcParam::SOSPRIORITIZE]->appendKwd("high", CbcParameters::SOSHigh);
  parameters_[CbcParam::SOSPRIORITIZE]->appendKwd("low", CbcParameters::SOSLow);
  parameters_[CbcParam::SOSPRIORITIZE]->appendKwd("orderhigh", CbcParameters::SOSOrderHigh);
  parameters_[CbcParam::SOSPRIORITIZE]->appendKwd("orderlow", CbcParameters::SOSOrderLow);

  parameters_[CbcParam::STRATEGY]->setup(
    "strat!egy", "Switches on groups of features",
    "Selects a preset configuration that adjusts cuts, heuristics, and "
    "solver tuning as a group.\n\n"
    "  easy (0): A lighter configuration. Uses Gomory cuts with a looser "
    "tolerance (0.01 at root), shorter FPump runs (20 passes, tune=1003), "
    "no preprocessing tuning, and disables RINS and DivingCoefficient.\n\n"
    "  default (1): The recommended configuration. Tightens Gomory and "
    "TwoMir cut tolerances, runs FPump more aggressively (30 passes, "
    "tune=1005043), enables DivingCoefficient and RINS heuristics, and "
    "activates probing cuts (ifmove). This is what runs when no -strategy "
    "flag is given.\n\n"
    "  aggressive (2): Reserved for future use; currently identical to "
    "default.");
  parameters_[CbcParam::STRATEGY]->appendKwd("easy", CbcParameters::StrategyEasy);
  parameters_[CbcParam::STRATEGY]->appendKwd("default", CbcParameters::StrategyDefault);
  parameters_[CbcParam::STRATEGY]->appendKwd("aggressive", CbcParameters::StrategyAggressive);

  parameters_[CbcParam::TIMEMODE]->setup(
    "timeM!ode", "Whether to use CPU or elapsed time",
    "elapsed uses elapsed (wall-clock) time for stopping, while cpu uses CPU "
    "time. Elapsed is the default as it is more natural for users. (On "
    "Windows, elapsed time is always used).");
  parameters_[CbcParam::TIMEMODE]->appendKwd("cpu", CbcParameters::ClockCpu);
  parameters_[CbcParam::TIMEMODE]->appendKwd("elapsed", CbcParameters::ClockElapsed);

  parameters_[CbcParam::USECGRAPH]->setup(
    "cgraph",
    "Whether to use the conflict graph-based preprocessing and cut "
    "separation routines.",
    "This switches the conflict graph-based preprocessing and cut separation "
    "routines (CglBKClique, CglOddWheel and CliqueStrengthening) on or off. "
    "Values: \n\t off: turns these routines off;\n\t on: turns these "
    "routines on; \n\t clq: turns these routines off and enables the cut "
    "separator of CglClique.");
  parameters_[CbcParam::USECGRAPH]->appendKwd("on", CbcParameters::CGraphOn);
  parameters_[CbcParam::USECGRAPH]->appendKwd("off", CbcParameters::CGraphOff);
  parameters_[CbcParam::USECGRAPH]->appendKwd("clq", CbcParameters::CGraphClique);

  parameters_[CbcParam::BOUNDPROPLEVEL]->setup(
    "boundPropL!evel",
    "Aggression level for bound propagation before solve",
    "Controls how aggressively bound propagation tightens variable bounds "
    "before the initial LP solve.\n"
    "  off:       disabled (falls back to singletonBounds setting).\n"
    "  singletons: singleton rows only — same as singletonBounds on.\n"
    "  milpbt:    singletons then knapsack-based bound propagation for up to "
    "boundPropMaxRounds rounds (default 100, effectively fixpoint).\n"
    "  fixpoint:  singletons then bound propagation until no new fixings are "
    "found, regardless of boundPropMaxRounds.");
  parameters_[CbcParam::BOUNDPROPLEVEL]->appendKwd(
    "off", CbcParameters::BndPropOff);
  parameters_[CbcParam::BOUNDPROPLEVEL]->appendKwd(
    "singletons", CbcParameters::BndPropSingletons);
  parameters_[CbcParam::BOUNDPROPLEVEL]->appendKwd(
    "milpbt", CbcParameters::BndPropMILPbt);
  parameters_[CbcParam::BOUNDPROPLEVEL]->appendKwd(
    "fixpoint", CbcParameters::BndPropFixpoint);

  parameters_[CbcParam::PROBLEMCLASS]->setup(
    "problem!Class",
    "Problem class override for auto-tuning",
    "Overrides problem classification for algorithm and cut tuning.\n"
    "  auto:         automatic detection using instance features (default)\n"
    "  general:      general MIP (disables special class auto-tuning)\n"
    "  partitioning: pure set partitioning (all rows sum x_j = 1)\n"
    "  packing:      pure set packing (all rows sum x_j <= 1)\n"
    "  partpack:     set partitioning and packing (sum x_j = 1 or <= 1, like rmp11)\n"
    "  covering:     pure set covering (all rows sum x_j >= 1)\n"
    "  mixedspp:     mixed SPP (100% of rows are partitioning/packing/covering)\n"
    "  mostlyspp:    mostly SPP (>= 85% of rows are SPP)\n"
    "  knapsack:     0-1 knapsack problem\n"
    "  general01:    general 0-1 MIP");
  parameters_[CbcParam::PROBLEMCLASS]->appendKwd("auto", CbcParameters::ProbClassAuto);
  parameters_[CbcParam::PROBLEMCLASS]->appendKwd("general", CbcParameters::ProbClassGeneral);
  parameters_[CbcParam::PROBLEMCLASS]->appendKwd("partitioning", CbcParameters::ProbClassPartitioning);
  parameters_[CbcParam::PROBLEMCLASS]->appendKwd("packing", CbcParameters::ProbClassPacking);
  parameters_[CbcParam::PROBLEMCLASS]->appendKwd("partpack", CbcParameters::ProbClassPartPack);
  parameters_[CbcParam::PROBLEMCLASS]->appendKwd("covering", CbcParameters::ProbClassCovering);
  parameters_[CbcParam::PROBLEMCLASS]->appendKwd("mixedspp", CbcParameters::ProbClassMixedSPP);
  parameters_[CbcParam::PROBLEMCLASS]->appendKwd("mostlyspp", CbcParameters::ProbClassMostlySPP);
  parameters_[CbcParam::PROBLEMCLASS]->appendKwd("knapsack", CbcParameters::ProbClassKnapsack);
  parameters_[CbcParam::PROBLEMCLASS]->appendKwd("general01", CbcParameters::ProbClassGeneral01);

  parameters_[CbcParam::MIPSTARTFIX]->setup(
    "mipStartF!ix",
    "Which columns a mip start fixes before its LP is re-solved",
    "A mip start normally names the integer variables and leaves the "
    "continuous ones to be recovered by solving the LP with those fixed.\n"
    "  integerZero: fix integers only, and take every integer the start does "
    "not mention to be zero -- which is what a start listing just the nonzero "
    "integers means.\n"
    "  integer:     fix integers only, leaving unmentioned ones free between "
    "their own bounds.\n"
    "  all:         fix supplied continuous values too. This pins down more of "
    "the solution, but a rounding error in a supplied value can make the LP "
    "infeasible; when that happens the continuous columns are released and the "
    "LP is retried with just the integers fixed.");
  parameters_[CbcParam::MIPSTARTFIX]->appendKwd(
    "integerZero", CbcParameters::MipStartFixIntZero);
  parameters_[CbcParam::MIPSTARTFIX]->appendKwd(
    "integer", CbcParameters::MipStartFixInt);
  parameters_[CbcParam::MIPSTARTFIX]->appendKwd(
    "all", CbcParameters::MipStartFixAll);

  parameters_[CbcParam::LPMETHOD]->setup(
    "lpM!ethod",
    "Which LP algorithm to use for the initial LP relaxation solve",
    "Controls which LP algorithm is used when -solve or -initialSolve "
    "triggers the root LP relaxation.\n"
    "  dual:      dual simplex. (default)\n"
    "  primal:    primal simplex.\n"
    "  barrier:   interior-point (barrier) method.\n"
    "  racing:    opportunistic parallel LP racing -- multiple LP method "
    "configurations are run in parallel threads and the first to reach "
    "optimality wins. Two threads race dual simplex (perturbation 72) "
    "against primal with 50 Idiot crash passes (perturbation 50). Three "
    "or more threads add barrier with native Cholesky and crossover; at "
    "most three LP workers run. Requires at least 2 threads (-threads).\n"
    "  recommend: sequential feature-based selection using four ordered "
    "primal/Idiot exceptions and dual simplex with perturbation 72 otherwise "
    "(see CbcLpParamScorer). These settings apply only to the initial LP; "
    "reoptMethod/reoptPertValue/reoptPresolve control later resolves.\n"
    "  auto:      picks racing when running in parallel (threads >= 2) or "
    "recommend when fewer than two threads are available.");
  parameters_[CbcParam::LPMETHOD]->appendKwd(
    "dual", CbcParameters::LPDual);
  parameters_[CbcParam::LPMETHOD]->appendKwd(
    "primal", CbcParameters::LPPrimal);
  parameters_[CbcParam::LPMETHOD]->appendKwd(
    "barrier", CbcParameters::LPBarrier);
  parameters_[CbcParam::LPMETHOD]->appendKwd(
    "auto", CbcParameters::LPAuto);
  parameters_[CbcParam::LPMETHOD]->appendKwd(
    "racing", CbcParameters::LPRacing);
  parameters_[CbcParam::LPMETHOD]->appendKwd(
    "recommend", CbcParameters::LPRecommend);

  parameters_[CbcParam::REOPTMETHOD]->setup(
    "reoptM!ethod", "LP algorithm for reoptimization after the initial LP",
    "Independent of lpMethod. Applies to ordinary resolve() calls, including "
    "cut-loop and node LPs and Cbc_resolve(), but not specialized strong-branching "
    "hot starts or fast fathoming.\n"
    "  auto: preserves existing algorithm hints and optimized simplex paths "
    "(normally dual, with primal used by some heuristics). This is the default.\n"
    "  dual/primal: starts from the current basis using the selected simplex "
    "algorithm, overriding algorithm hints. Numerical recovery may switch algorithms.\n"
    "  barrier: interior point with crossover to a new basis; does not warm-start "
    "the interior-point iteration from the simplex basis.\n"
    "  racing: races warm dual and primal simplex on basis-preserving clones. "
    "Requires at least 2 threads. No Idiot crash, Sprint or root-LP recommendation.\n"
    "Existing dualPivot, primalPivot, scaling, psi and tolerances still apply. "
    "Use reoptPertValue and reoptPresolve for phase-specific overrides.");
  parameters_[CbcParam::REOPTMETHOD]->appendKwd("auto", CbcParameters::ReoptAuto);
  parameters_[CbcParam::REOPTMETHOD]->appendKwd("dual", CbcParameters::ReoptDual);
  parameters_[CbcParam::REOPTMETHOD]->appendKwd("primal", CbcParameters::ReoptPrimal);
  parameters_[CbcParam::REOPTMETHOD]->appendKwd("barrier", CbcParameters::ReoptBarrier);
  parameters_[CbcParam::REOPTMETHOD]->appendKwd("racing", CbcParameters::ReoptRacing);
  parameters_[CbcParam::REOPTPRESOLVE]->setup(
    "reoptP!resolve", "Presolve for reoptimization",
    "auto: retain the existing resolve presolve hint (normally off). "
    "off: reuse the current model and basis without presolve. "
    "on: presolve each reoptimization and postsolve back to the original rows "
    "and columns; this adds overhead and can lose warm-start benefits.");
  parameters_[CbcParam::REOPTPRESOLVE]->appendKwd("auto", CbcParameters::ReoptPresolveAuto);
  parameters_[CbcParam::REOPTPRESOLVE]->appendKwd("off", CbcParameters::ReoptPresolveOff);
  parameters_[CbcParam::REOPTPRESOLVE]->appendKwd("on", CbcParameters::ReoptPresolveOn);

  parameters_[CbcParam::RANKCONFLICTTYPE]->setup(
    "rankConflictType",
    "Formula for combining directional conflict degrees into a single score.",
    "Controls how d0 (conflicts when x=0) and d1 (conflicts when x=1) are "
    "combined: \n\t sum: d0+d1 — total propagation power (default);"
    "\n\t min: min(d0,d1) — both directions must be strong; "
    "\n\t product: sqrt(d0*d1) — product score analog, rewards balance.");
  parameters_[CbcParam::RANKCONFLICTTYPE]->appendKwd("sum", 1);
  parameters_[CbcParam::RANKCONFLICTTYPE]->appendKwd("min", 0);
  parameters_[CbcParam::RANKCONFLICTTYPE]->appendKwd("product", 2);

  parameters_[CbcParam::NODEBOUNDPROP]->setup(
    "nodeBoundP!rop",
    "Run bound propagation at B&B nodes",
    "When enabled, runs knapsack-based bound propagation after branching "
    "decisions are applied at each node (subject to depth constraints), "
    "before the LP is solved. "
    "Can detect infeasibility earlier and fix additional variables. "
    "Controlled by nodeBoundPropMaxDepth and "
    "nodeBoundPropDepthInterval.");
  parameters_[CbcParam::NODEBOUNDPROP]->appendKwd("off", 0);
  parameters_[CbcParam::NODEBOUNDPROP]->appendKwd("on", 1);
}

// ###########################################################################
// ###########################################################################

void CbcParameters::addCbcSolverDblParams()
{
  for (int code = CbcParam::FIRSTDBLPARAM + 1;
    code < CbcParam::LASTDBLPARAM; code++) {
    getParam(code)->setPushFunc(CbcParamUtils::pushCbcSolverDblParam);
  }

#define CBC_HC_DBL_SETUP(ID, N)                                                                                \
  parameters_[CbcParam::HC_##ID##_DECAY]->setup(N "Decay",                                                     \
    "Back-off growth of the " N " interval after unproductive runs", 0.0, 1.0e6,                               \
    "Every " N "Window runs, if fewer than " N "MinSuccess of them improved the incumbent, "                   \
    "the interval between runs is multiplied by (1 + this). 0 switches the back-off off. "                     \
    "auto: the heuristic's built-in value.",                                                                   \
    CoinParam::displayPriorityLow);                                                                            \
  parameters_[CbcParam::HC_##ID##_MINSUCCESS]->setup(N "MinSuccess",                                           \
    "Success rate below which " N " backs off", 0.0, 1.0,                                                      \
    "See " N "Decay. auto: the heuristic's built-in value (1/3).", CoinParam::displayPriorityLow);             \
  parameters_[CbcParam::HC_##ID##_TIMESHARE]->setup(N "TimeShare",                                             \
    "Largest fraction of the elapsed time " N " may use", 0.0, 1.0,                                            \
    "Once the heuristic has used more than this fraction of the elapsed solve time it is not started "         \
    "again until the fraction drops. 0 means no limit. auto: no limit.",                                       \
    CoinParam::displayPriorityLow);                                                                            \
  for (int c : { CbcParam::HC_##ID##_DECAY, CbcParam::HC_##ID##_MINSUCCESS, CbcParam::HC_##ID##_TIMESHARE }) { \
    parameters_[c]->setAutoAllowed();                                                                          \
    parameters_[c]->setDefault(CoinParam::autoDblValue());                                                     \
    parameters_[c]->setTopic("Heuristics");                                                                    \
  }
  CBC_HEUR_CONTROL_LIST(CBC_HC_DBL_SETUP)

  parameters_[CbcParam::ARTIFICIALCOST]->setup(
    "artif!icialCost",
    "Costs >= this treated as artificials in feasibility pump", 0.0,
    COIN_DBL_MAX, "", CoinParam::displayPriorityLow);

  parameters_[CbcParam::DEXTRA3]->setup(
    "dextra3", "Extra double parameter 3", -COIN_DBL_MAX, COIN_DBL_MAX,
    "", CoinParam::displayPriorityNone);

  parameters_[CbcParam::DEXTRA4]->setup(
    "dextra4", "Extra double parameter 4", -COIN_DBL_MAX, COIN_DBL_MAX,
    "", CoinParam::displayPriorityNone);

  parameters_[CbcParam::DEXTRA5]->setup(
    "dextra5", "Extra double parameter 5", -COIN_DBL_MAX, COIN_DBL_MAX,
    "", CoinParam::displayPriorityNone);

  parameters_[CbcParam::DJFIX]->setup(
    "fix!OnDj", "Try heuristic that fixes variables based on reduced costs",
    -1.0e20, 1.0e20,
    "If set, integer variables with reduced costs greater than the specified "
    "value will be fixed before branch and bound - use with extreme "
    "caution!");

  parameters_[CbcParam::FAKECUTOFF]->setup(
    "pumpC!utoff", "Fake cutoff for use in feasibility pump", -COIN_DBL_MAX,
    COIN_DBL_MAX,
    "A value of 0.0 means off. Otherwise, add a constraint forcing objective "
    "below this value in feasibility pump",
    CoinParam::displayPriorityLow);

  parameters_[CbcParam::FAKEINCREMENT]->setup(
    "pumpI!ncrement", "Fake increment for use in feasibility pump",
    -COIN_DBL_MAX, COIN_DBL_MAX,
    "A value of 0.0 means off. Otherwise, add a constraint forcing objective "
    "below this value in feasibility pump",
    CoinParam::displayPriorityLow);

  parameters_[CbcParam::KERNELPUMPTIME]->setup(
    "kernelPumpTime", "Time limit per call of the Kernel Pump heuristic",
    0.0, 1.0e10,
    "Seconds, shared equally among the kernel and bucket subproblems. The "
    "time left in the solve (seconds) also limits each call.",
    CoinParam::displayPriorityLow);

  parameters_[CbcParam::SPPGRASPTIME]->setup(
    "sppGraspTime", "Safety time limit per call of the sppGrasp heuristic",
    0.0, 1.0e10,
    "Each call of the set partitioning slack GRASP heuristic (see sppGrasp) "
    "stops on sppGraspWork or sppGraspNoImprove, which are deterministic; "
    "this time limit (seconds) is only a safety net and makes the result "
    "depend on the machine when it is reached. The heuristic runs on the "
    "original model after the root LP, before preprocessing, and (when the "
    "preprocessed model keeps the structure) again at the root of branch "
    "and bound, starting from the incumbent.",
    CoinParam::displayPriorityLow);

  parameters_[CbcParam::SPPGRASPWORK]->setup(
    "sppGraspWork", "Work limit per call of the sppGrasp heuristic", 0.0,
    1.0e10,
    "Deterministic budget of each call of the sppGrasp heuristic, in "
    "millions of basic operations (mostly matrix entries visited); roughly "
    "500-1000 per second on a current machine. 0 means no limit. See also "
    "sppGraspNoImprove and sppGraspTime.",
    CoinParam::displayPriorityLow);

  parameters_[CbcParam::SPPGRASPARTIFICIAL]->setup(
    "sppGraspArtificial",
    "Artificial slack penalty factor of the sppGrasp heuristic",
    0.0, 1.0e10,
    "Lets the sppGrasp heuristic run on set partitioning/packing problems "
    "where some partitioning rows have no singleton (slack) column: it adds "
    "temporary artificial slacks to those rows, costing the row's most "
    "expensive column plus (this factor - 1) times the largest cost, and "
    "multiplies that penalty while the best solution still uses one. Only "
    "solutions without artificials are kept. The feasibility pump stays on "
    "for these problems. 0 switches this off.",
    CoinParam::displayPriorityLow);

  parameters_[CbcParam::SPPGRASPDESTROYROWS]->setup(
    "sppGraspDestroyRows",
    "Initial number of rows destroyed by sppGrasp LNS",
    1, COIN_INT_MAX,
    "The legacy default is 5; decrease this for a smaller starting neighborhood.",
    CoinParam::displayPriorityLow);

  parameters_[CbcParam::SPPGRASPSTALL]->setup(
    "sppGraspStall", "SppGrasp LNS iterations before destroy size grows",
    0, COIN_INT_MAX,
    "Experimental neighborhood control. 0 disables stall-based growth; "
    "the legacy default is 200.",
    CoinParam::displayPriorityLow);

  parameters_[CbcParam::SPPGRASPDESTROYGROW]->setup(
    "sppGraspDestroyGrow",
    "Probability of growing sppGrasp destroy size",
    0.0, 1.0,
    "Experimental neighborhood control. At each LNS iteration, the "
    "destroyed-row count may geometrically grow up to its maximum. The "
    "legacy default is 0.",
    CoinParam::displayPriorityLow);

  parameters_[CbcParam::SPPGRASPRELATEDROWS]->setup(
    "sppGraspRelatedRows",
    "Probability of selecting related sppGrasp rows",
    0.0, 1.0,
    "Experimental neighborhood control. Related rows are drawn from rows "
    "freed by earlier seeds in the same LNS iteration. The legacy default "
    "is 0.",
    CoinParam::displayPriorityLow);

  parameters_[CbcParam::SPPGRASPREALSTALLWORK]->setup(
    "sppGraspRealStallWork",
    "SppGrasp work without a better real-feasible solution",
    0.0, 1.0e10,
    "Optional deterministic continuation gate, in millions of work units. "
    "After SppGrasp has found a real-feasible solution, stop its LNS call "
    "when this much work has elapsed without a better real-feasible "
    "incumbent. A missing real solution never triggers this gate; "
    "sppGraspWork and sppGraspNoImprove remain independent safety limits. "
    "0 disables the gate (default).",
    CoinParam::displayPriorityLow);

  parameters_[CbcParam::SPPGRASPMINNATIVECOVERAGE]->setup(
    "sppGraspMinNativeCoverage",
    "Minimum fraction of partitioning rows with native private columns",
    0.0, 1.0,
    "Experimental opt-in structural activation policy. 0 preserves legacy "
    "behavior (default). A positive threshold is checked separately on the "
    "original model and the current active root/cut model, after bounds and "
    "complement normalization. Only usable real degree-one columns count; "
    "artificial columns never count. Forced columns conservatively fail the "
    "gate. 1 requires full native coverage; 0.5 requires at least half. "
    "Skipped SppGrasp does not automatically suppress feasibility pump. "
    "Explicit sppGrasp off and feas on/off remain respected.",
    CoinParam::displayPriorityLow);

  parameters_[CbcParam::SPPGRASPTUNINGPROFILE]->setup(
    "sppGraspTuningProfile",
    "Experimental conditional SppGrasp parameter file",
    "A plain text file of benchmark-option-name value pairs, one per line. "
    "Only forced-free active models with at least 50% real private-column "
    "coverage receive these parameters. Lower-coverage or unsupported active "
    "models retain the current legacy/user settings; they are not disabled. "
    "Artificial columns do not count. Existing explicit SppGrasp parameter "
    "overrides take precedence. No profile is loaded by default. This does "
    "not change SppGrasp ON/OFF, FPump settings or global time/node limits.",
    CoinParam::displayPriorityLow);

  parameters_[CbcParam::SMALLBAB]->setup(
    "fraction!forBAB", "Fraction in feasibility pump", 1.0e-5, 1.1,
    "After a pass in the feasibility pump, variables which have not moved "
    "about are fixed and if the preprocessed model is smaller than this "
    "fraction of the original problem, a few nodes of branch and bound are "
    "done on the reduced problem.",
    CoinParam::displayPriorityLow);

  parameters_[CbcParam::TIGHTENFACTOR]->setup(
    "tighten!Factor",
    "Tighten bounds using value times largest activity at continuous "
    "solution",
    0.0, COIN_DBL_MAX, "This sleazy trick can help on some problems.");

  parameters_[CbcParam::RINSCLOSEMAXDIST]->setup(
    "rinsClose!MaxDist",
    "Maximum fractional distance for RINS close-fixing fallback",
    0.0, 0.5,
    "When the standard RINS fix-count threshold (>20%% of integers must "
    "agree between LP and best solution) is not met, integer variables "
    "whose current LP value is within this distance of the corresponding "
    "best-solution integer value are sorted by closeness and greedily "
    "fixed (closest first) until the threshold is satisfied. A value of "
    "0.0 disables the fallback. Default: 0.4. Typical useful values: 0.2-0.5.",
    CoinParam::displayPriorityLow);

  parameters_[CbcParam::LPTIMEFREQ]->setup(
    "lpTimeFreq", "Print LP progress every N seconds (0 = disabled).",
    0.0, COIN_DBL_MAX,
    "When solving the LP relaxation at the root node, print a progress "
    "row every N seconds. Set to 0 to disable time-based printing. "
    "Use lpIterFreq for iteration-based printing.",
    CoinParam::displayPriorityHigh);

  parameters_[CbcParam::FPUMPTIMEFREQ]->setup(
    "fpumpTimeFreq",
    "Print feasibility pump progress every N seconds (0 = disabled, default 5).",
    0.0, 1e10, "", CoinParam::displayPriorityLow);

  parameters_[CbcParam::PROGRESSMINCHANGE]->setup(
    "progressMinC!hange",
    "Minimum relative dual bound improvement recorded by progressCsv",
    0.0, 1.0,
    "A dual bound row is appended to the progressCsv file only if the bound "
    "improved by at least this fraction of max(1,|bound|) since the last "
    "recorded one. Incumbents, the start and the final state are always "
    "recorded. 0 records every improvement. Default 1e-4.",
    CoinParam::displayPriorityLow);

  parameters_[CbcParam::PROGRESSINTERVAL]->setup(
    "progressInt!erval",
    "Seconds without a progress event after which a heartbeat is sent",
    0.0, 1.0e10,
    "The progress event (progressCsv, the C progress callbacks) fires on every "
    "incumbent and on every dual bound improvement of at least progressMinChange. "
    "If neither happens for this many seconds a heartbeat (source \"tick\") is "
    "sent, so a monitor sees the search is alive. Heartbeats are not written to "
    "the progressCsv file. 0 disables them. Default 1.",
    CoinParam::displayPriorityLow);

  parameters_[CbcParam::MINIMUMDROP]->setup(
    "minD!rop", "Minimum objective improvement for a root cut pass to count",
    0.0, COIN_DBL_MAX,
    "Root cut generation stops once a pass improves the objective by less "
    "than this, unless passCuts (or the cutPassSmall/cutPassMedium/cutPassLarge "
    "value it resolves to) is negative. The default, auto, is "
    "min(0.05, 1e-5*|objective| + 1e-5), using the LP objective when "
    "branch-and-bound is set up. The choice is logged.");
  parameters_[CbcParam::MINIMUMDROP]->setAutoAllowed();

  parameters_[CbcParam::RANKCONFLICT]->setup(
    "rankConflict",
    "Weight for conflict-graph degree in strong branching sort-key (0 = disabled).",
    0.0, 100.0,
    "When positive, the conflict graph degree of binary variables is used to "
    "augment the pseudo-cost-based sort key that determines which candidates "
    "receive strong branching LP solves. Higher-degree variables (those whose "
    "branching triggers more propagations) are prioritized. The boost factor "
    "is (1 + weight * scaledScore), where scaledScore depends on rankConflictType "
    "and the per-trust scaling powers. Default 0.2 (enabled, sum formula). "
    "Set to 0.0 to disable. Typical useful range: 0.1 to 0.5.",
    CoinParam::displayPriorityHigh);

  parameters_[CbcParam::RANKCONFLICTPOWERTRUSTED]->setup(
    "rankConflictPowerTrusted",
    "Scaling exponent for conflict score when pseudo-costs are trusted (sqrt = 0.5).",
    0.0, 1.0,
    "When pseudo-cost observations are sufficient (trusted), conflict information "
    "acts as a gentle tie-breaker. The raw conflict score is raised to this power "
    "before weighting: 0.5 = square root (default, mild nudge), 0.333 = cube root "
    "(very mild), 1.0 = linear (full influence even when trusted).",
    CoinParam::displayPriorityLow);

  parameters_[CbcParam::RANKCONFLICTPOWERUNTRUSTED]->setup(
    "rankConflictPowerUntrusted",
    "Scaling exponent for conflict score when pseudo-costs are untrusted (linear = 1.0).",
    0.0, 1.0,
    "When pseudo-cost observations are insufficient (untrusted), conflict information "
    "is given stronger influence. The raw conflict score is raised to this power: "
    "1.0 = linear (default, full influence), 0.5 = square root (moderate).",
    CoinParam::displayPriorityLow);

  parameters_[CbcParam::RANKRANGE]->setup(
    "rankRange",
    "Weight for variable-range criterion 1/min(maxRange,ub-lb) in strong branching sort-key (0 = disabled).",
    0.0, 100.0,
    "When positive, the domain width of integer variables is used to augment the "
    "sort key that determines which candidates receive strong branching LP solves. "
    "Score = 1/min(rankRangeMax, ub-lb): binary [0,1] scores 1.0, domains >= rankRangeMax "
    "score 1/rankRangeMax (floor), preventing large/unbounded vars from collapsing to ~0. "
    "Applies to all integer variables (not just binary). "
    "The boost factor is (1 + weight * scaledScore). "
    "Default 0.0 (disabled). Typical useful range: 0.01 to 0.3.",
    CoinParam::displayPriorityHigh);

  parameters_[CbcParam::RANKRANGEPOWERTRUSTED]->setup(
    "rankRangePowerTrusted",
    "Scaling exponent for range score when pseudo-costs are trusted (sqrt = 0.5).",
    0.0, 1.0,
    "When pseudo-cost observations are sufficient (trusted), range information acts "
    "as a gentle tie-breaker. The raw score 1/min(maxRange,ub-lb) is raised to this power: "
    "0.5 = square root (default, mild nudge), 0.333 = cube root, 1.0 = linear.",
    CoinParam::displayPriorityLow);

  parameters_[CbcParam::RANKRANGEPOWERUNTRUSTED]->setup(
    "rankRangePowerUntrusted",
    "Scaling exponent for range score when pseudo-costs are untrusted (linear = 1.0).",
    0.0, 1.0,
    "When pseudo-cost observations are insufficient, range information is given "
    "stronger influence. 1.0 = linear (default), 0.5 = square root (moderate).",
    CoinParam::displayPriorityLow);

  parameters_[CbcParam::RANKRANGEMAXRANGE]->setup(
    "rankRangeMax",
    "Cap on domain width for range criterion: score = 1/min(rankRangeMax, ub-lb). Default 10.",
    1.0, 1e30,
    "Variables with domain width >= rankRangeMax all receive the same floor score "
    "(1/rankRangeMax), preventing large or unbounded integer domains from collapsing "
    "to a near-zero range score. Binary [0,1] always scores 1.0 (unaffected). "
    "Default 10.0: domains of 10 or wider are treated equally (floor score = 0.1). "
    "Increase to give more differentiation among wider domains.",
    CoinParam::displayPriorityLow);

  parameters_[CbcParam::RANKOBJCOEFF]->setup(
    "rankObjCoeff",
    "Weight for objective coefficient magnitude criterion |c_j|^power in strong branching sort-key (0 = disabled).",
    0.0, 100.0,
    "When positive, the absolute value of a variable's objective coefficient |c_j| is used "
    "to augment the sort key that determines strong branching candidate priority. "
    "Score = |c_j|^scalingPower. Variables not in the objective (c_j=0) receive no boost. "
    "Most useful for untrusted variables where pseudo-costs are unreliable; for trusted "
    "variables pseudo-costs already capture the objective coefficient implicitly. "
    "Default 0.0 (disabled). Typical useful range: 0.01 to 0.3.",
    CoinParam::displayPriorityHigh);

  parameters_[CbcParam::RANKOBJCOEFFPOWERTRUSTED]->setup(
    "rankObjCoeffPowerTrusted",
    "Scaling exponent for obj-coeff score when pseudo-costs are trusted. Default 0.1 (very slow growth).",
    0.0, 1.0,
    "When pseudo-cost observations are sufficient, objective coefficient acts as a "
    "gentle tie-breaker. Score = |c_j|^power: 0.1 (default) gives c=100→1.58, "
    "c=10000→2.51. Use 0.05 for even milder effect, 0.2 for more influence.",
    CoinParam::displayPriorityLow);

  parameters_[CbcParam::RANKOBJCOEFFPOWERUNTRUSTED]->setup(
    "rankObjCoeffPowerUntrusted",
    "Scaling exponent for obj-coeff score when pseudo-costs are untrusted. Default 0.2.",
    0.0, 1.0,
    "When pseudo-cost observations are insufficient, objective coefficient is allowed "
    "more influence. 0.2 (default): c=100→2.51, c=10000→6.31. Use 0.1 to match "
    "trusted, or 0.5 for sqrt (moderate growth).",
    CoinParam::displayPriorityLow);

  parameters_[CbcParam::RANKNONZEROS]->setup(
    "rankNonzeros",
    "Weight for column non-zeros criterion nz^power in strong branching sort-key (0 = disabled).",
    0.0, 100.0,
    "When positive, the number of constraints a variable appears in is used to "
    "augment the sort key that determines strong branching candidate priority. "
    "Score = nz^scalingPower (default 4th-root, very slow growth). "
    "Variables appearing in many constraints propagate their fixing more broadly. "
    "Applies to all integer variables. Designed as a cheap tie-breaker. "
    "Default 0.0 (disabled). Typical useful range: 0.01 to 0.1.",
    CoinParam::displayPriorityHigh);

  parameters_[CbcParam::RANKNONZEROSPOWERTRUSTED]->setup(
    "rankNonzerosPowerTrusted",
    "Scaling exponent for nz score when pseudo-costs are trusted (4th-root = 0.25).",
    0.0, 1.0,
    "When pseudo-cost observations are sufficient, nz information acts as a "
    "gentle tie-breaker. Score = nz^power: 0.25 = 4th root (default, very slow "
    "growth), 0.5 = sqrt, 1.0 = linear.",
    CoinParam::displayPriorityLow);

  parameters_[CbcParam::RANKNONZEROSPOWERUNTRUSTED]->setup(
    "rankNonzerosPowerUntrusted",
    "Scaling exponent for nz score when pseudo-costs are untrusted (sqrt = 0.5).",
    0.0, 1.0,
    "When pseudo-cost observations are insufficient, nz information is given "
    "slightly more influence. 0.5 = sqrt (default), 1.0 = linear.",
    CoinParam::displayPriorityLow);

  parameters_[CbcParam::RANKCONFLICTMAXPERCBIN]->setup(
    "rankConflictMaxPercBin",
    "Maximum % of binary integer variables for the conflict ranker to activate (default 97).",
    0.0, 100.0,
    "The conflict-graph ranker is beneficial primarily on mixed-integer problems "
    "(where not all integer variables are binary). When the fraction of binary "
    "variables among all integer variables is >= this threshold, the ranker is "
    "automatically disabled to avoid performance regressions on near-pure-binary "
    "instances. Set to 100 to always activate regardless of binary fraction.",
    CoinParam::displayPriorityLow);
  parameters_[CbcParam::RANKCONFLICTMAXPERCBIN]->setDefault(97.0);
}

// ###########################################################################
// ###########################################################################

void CbcParameters::addCbcSolverIntParams()
{

  for (int code = CbcParam::FIRSTINTPARAM + 1;
    code < CbcParam::LASTINTPARAM; code++) {
    getParam(code)->setPushFunc(CbcParamUtils::pushCbcSolverIntParam);
  }

  parameters_[CbcParam::REOPTPERTVALUE]->setup(
    "reoptPertV!alue", "Perturbation value for reoptimization only",
    -5000, 102,
    "-1 (default): inherit the persistent pertValue setting, normally 50. "
    "Other values override perturbation on each ordinary resolve() without "
    "changing the initial LP settings. 100 disables perturbation. "
    "This override takes precedence over temporary resolve perturbation options.");

#define CBC_HC_INT_SETUP(ID, N)                                                                                                     \
  parameters_[CbcParam::HC_##ID##_EVERY]->setup(N "Every",                                                                          \
    "Interval (nodes or depth) between " N " attempts", 1, COIN_INT_MAX,                                                            \
    "The K of " N "Schedule. auto: the heuristic's built-in value.", CoinParam::displayPriorityLow);                                \
  parameters_[CbcParam::HC_##ID##_WINDOW]->setup(N "Window",                                                                        \
    "Runs between success-rate checks for " N, 1, COIN_INT_MAX,                                                                     \
    "See " N "Decay. auto: the heuristic's built-in value (10).", CoinParam::displayPriorityLow);                                   \
  parameters_[CbcParam::HC_##ID##_MAXFAIL]->setup(N "MaxFail",                                                                      \
    "Pause " N " after this many failed runs on the same incumbent", 0, COIN_INT_MAX,                                               \
    "The heuristic resumes as soon as the incumbent improves. 0 never pauses. auto: never pauses.",                                 \
    CoinParam::displayPriorityLow);                                                                                                 \
  parameters_[CbcParam::HC_##ID##_NODES]->setup(N "Nodes",                                                                          \
    "Node limit of the sub-MIP solved by " N, 1, COIN_INT_MAX,                                                                      \
    "auto: the heuristic's built-in value.", CoinParam::displayPriorityLow);                                                        \
  for (int c : { CbcParam::HC_##ID##_EVERY, CbcParam::HC_##ID##_WINDOW, CbcParam::HC_##ID##_MAXFAIL, CbcParam::HC_##ID##_NODES }) { \
    parameters_[c]->setAutoAllowed();                                                                                               \
    parameters_[c]->setDefault(CoinParam::autoIntValue());                                                                          \
    parameters_[c]->setTopic("Heuristics");                                                                                         \
  }
  CBC_HEUR_CONTROL_LIST(CBC_HC_INT_SETUP)

  parameters_[CbcParam::AGGREGATEMIXED]->setup(
    "agg!regatelevel", "Level of aggregation used in CglMixedRounding", -1, 5,
    "MixedIntegerRounding2 can work on constraints created by aggregating "
    "constraints in model.  Although the coding for this has been in for "
    "some time, it is being modified and the user may wish to play with this. "
    "-1 varies the level at various times.");

  parameters_[CbcParam::BKPIVOTINGSTRATEGY]->setup(
    "bkpivot!ing", "Pivoting strategy used in Bron-Kerbosch algorithm", 0, 6);

  parameters_[CbcParam::BKMAXCALLS]->setup(
    "bkmaxcalls",
    "Maximum number of recursive calls made by Bron-Kerbosch algorithm", 1,
    COIN_INT_MAX);

  parameters_[CbcParam::BKCLQEXTMETHOD]->setup(
    "bkclqext!method",
    "Strategy used to extend violated cliques found by BK Clique Cut "
    "Separation routine",
    0, 5,
    "Sets the method used in the extension module of BK Clique Cut "
    "Separation routine: 0=no extension; 1=random; 2=degree; 3=modified "
    "degree; 4=reduced cost(inversely proportional); 5=reduced "
    "cost(inversely proportional) + modified degree");

  parameters_[CbcParam::CPP]->setup(
    "cpp!Generate", "Generates C++ code", 0, 4,
    "Once you like what the stand-alone solver does then this allows you to "
    "generate user_driver.cpp which approximates the code.  0 gives simplest "
    "driver, 1 generates saves and restores, 2 generates saves and restores "
    "even for variables at default value. 4 bit in cbc generates size "
    "dependent code rather than computed values.");

  parameters_[CbcParam::CUTDEPTH]->setup(
    "cutD!epth", "Depth in tree at which to do cuts", -1, COIN_INT_MAX,
    "Cut generators may be off, on only at the root, on if they look useful, "
    "and on at some interval.  If they are done every node then that is "
    "that, but it may be worth doing them every so often.  The original "
    "method was every so many nodes but it is more logical to do it whenever "
    "depth in tree is a multiple of K.  This option does that and defaults "
    "to -1 (off).");

  parameters_[CbcParam::CUTLENGTH]->setup(
    "cutL!ength", "Length of a cut", -1, COIN_INT_MAX,
    "At present this only applies to Gomory cuts. -1 (default) leaves as is. "
    "Any value >0 says that all cuts <= this length can be generated both at "
    "root node and in tree. 0 says to use some dynamic lengths.  If value "
    ">=10,000,000 then the length in tree is value%10000000 - so 10000100 "
    "means unlimited length at root and 100 in tree.");

  parameters_[CbcParam::CUTPASSINTREE]->setup(
    "passT!reeCuts",
    "Number of rounds that cut generators are applied in the tree",
    -COIN_INT_MAX, COIN_INT_MAX, "The default is 4 passes at each node, "
                                 "stopping early once the objective stops dropping. "
                                 "A negative value -n means that n passes are also applied if "
                                 "the objective does not drop.");

  parameters_[CbcParam::STOPCUTSDEPTH]->setup(
    "stopC!utsDepth",
    "Depth in the tree at which nodes stop getting cut passes",
    0, COIN_INT_MAX,
    "0, the default, sets no limit: tree nodes get the passes that "
    "passTreeCuts allows at every depth, as in Cbc 2.10. A value n > 0 "
    "limits nodes that would get more than one pass: those at depths 1 "
    "to n-1 get one pass and those at depth n or more get none. The root "
    "is not affected. Earlier versions of master had n = 6 compiled in.");

  parameters_[CbcParam::ROOTCUTFILTERSCOPE]->setup(
    "rootCutFilterSc!ope", "Root selection: 0 local, 1 global, 2 both",
    0, 2,
    "Combined-round selection using rootCutFilterScore (default 1: global). "
    "Global selection needs a nonzero score: with rootCutFilterScore 0, scope 0 "
    "is used. 0 restores the per-generator filters only. Mode 1 bypasses the generic "
    "per-generator filter at root; mode 2 retains it. Generator-internal "
    "filters remain active. Mandatory/branch cuts are protected. Existing "
    "cutFilter eligibility and parallelism settings apply. Tree and "
    "subproblem selection are unchanged.");

  parameters_[CbcParam::ROOTCUTREUSEPERIOD]->setup(
    "rootCutReuseP!eriod", "Scan removed root cuts every k rounds (0 = legacy)",
    0, COIN_INT_MAX,
    "0 preserves reuse only when generators produce no new cuts. Positive k "
    "also scans the existing removed-root-cut collection on rounds divisible "
    "by k, even with new cuts present. Violated cuts are ranked by normalized "
    "violation and capped by rootCutReuseMaxCuts. No new persistent pool is "
    "created; rejected generator candidates are not retained. Tree/subproblem "
    "behavior is unchanged.");
  parameters_[CbcParam::ROOTCUTREUSEMAXCUTS]->setup(
    "rootCutReuseM!axCuts", "Most removed cuts reactivated on a scheduled scan",
    1, COIN_INT_MAX,
    "Limits additional root reactivation when rootCutReusePeriod is positive. "
    "The existing no-new-cuts fallback is unchanged.");

  parameters_[CbcParam::CUTPASSSMALL]->setup(
    "cutPassS!mall", "Root cut passes for a small problem when passCuts is auto",
    -COIN_INT_MAX, COIN_INT_MAX,
    "Used when passCuts is auto and the problem has fewer rows than "
    "sizeSmallRows or fewer columns than sizeSmallCols. The default -100 "
    "means up to 100 passes, ignoring minDrop.");

  parameters_[CbcParam::ROOTCUTDROPPATIENCE]->setup(
    "rootCutDropP!atience", "Consecutive below-minDrop rounds before stopping root cuts",
    1, COIN_INT_MAX,
    "The default 2 requires two consecutive weak rounds; 1 restores the "
    "previous stopping rule. Values above 1 require this many consecutive root rounds with objective improvement "
    "below minDrop before stopping for insufficient progress; a successful "
    "round resets the counter. Existing progress-history exceptions still "
    "apply. This also delays stopping on empty or "
    "zero-iteration root rounds. The pass and time budgets still apply. "
    "Ignored for negative passCuts, nonpositive minDrop, tree nodes and "
    "heuristic subproblems.");
  parameters_[CbcParam::ROOTCUTFILTERSCORE]->setup(
    "rootCutFilterS!core", "Root cut score: legacy, efficacy or sparse efficacy",
    0, 4,
    "Root-only selection score (default 1). 0 preserves legacy fitness, "
    "which only the per-generator filters use, so it also sets "
    "rootCutFilterScope to 0; "
    "1 uses violation divided by the coefficient Euclidean norm; 2 also "
    "divides by total cut nonzeros. Modes 3 and 4 use the scores of 1 and 2 "
    "respectively but omit the best-per-column contest. All apply "
    "cutFilterMaxParallelism greedily in score order. Ranged, "
    "equality and mandatory cuts are retained. No tree/subproblem change.");

  parameters_[CbcParam::CUTPASSMEDIUM]->setup(
    "cutPassM!edium", "Root cut passes for a medium problem when passCuts is auto",
    -COIN_INT_MAX, COIN_INT_MAX,
    "Used when passCuts is auto and the problem is neither small nor has "
    "at least sizeLargeCols columns. The default 100 means up to 100 "
    "passes, stopping once a pass improves the objective by less than "
    "minDrop.");

  parameters_[CbcParam::CUTPASSLARGE]->setup(
    "cutPassL!arge", "Root cut passes for a large problem when passCuts is auto",
    -COIN_INT_MAX, COIN_INT_MAX,
    "Used when passCuts is auto and the problem is not small and has at "
    "least sizeLargeCols columns. The default 50 means up to 50 passes, "
    "stopping once a pass improves the objective by less than minDrop.");

  parameters_[CbcParam::SIZESMALLROWS]->setup(
    "sizeSmallRows", "Row count below which a problem is small",
    0, COIN_INT_MAX,
    "A problem with fewer rows than this, or fewer columns than "
    "sizeSmallCols, is small for the settings that are auto (at present "
    "passCuts).");

  parameters_[CbcParam::SIZESMALLCOLS]->setup(
    "sizeSmallCols", "Column count below which a problem is small",
    0, COIN_INT_MAX,
    "A problem with fewer columns than this, or fewer rows than "
    "sizeSmallRows, is small for the settings that are auto (at present "
    "passCuts).");

  parameters_[CbcParam::SIZELARGECOLS]->setup(
    "sizeLargeCols", "Column count from which a problem is large",
    0, COIN_INT_MAX,
    "A problem that is not small and has at least this many columns is "
    "large for the settings that are auto (at present passCuts).");

  parameters_[CbcParam::SIZEMINIBAB]->setup(
    "sizeMiniBab", "Rows plus columns below which depthMiniBab treats a problem as small",
    0, COIN_INT_MAX,
    "Used when depthMiniBab is auto or -1: a problem whose row and column "
    "counts add up to less than this is small.");

  parameters_[CbcParam::DEPTHMINIBAB]->setup(
    "depth!MiniBab", "Depth at which to try mini branch-and-bound",
    -COIN_INT_MAX, COIN_INT_MAX,
    "Rather a complicated parameter but can be useful. If >=0 the code "
    "does approximately 100 nodes of fast branch and bound (using Clp, "
    "saving factorizations etc.) every now and then at depth>=value. "
    "If negative, -2 means use Cplex if it is linked in; otherwise go into "
    "depth first complete search fast branch and bound when depth>= "
    "-value-2 (so -3 will use this at depth>=1), switched on only after "
    "500 nodes. -1 means off, except for a small problem (see sizeMiniBab) "
    "where it acts as -12. -999 means off for every problem. The default, "
    "auto, uses 5 for a small problem and 8 otherwise (1 with strategy "
    "easy). The actual logic is too twisted to describe here. The value "
    "chosen for auto or -1 is logged.");
  parameters_[CbcParam::DEPTHMINIBAB]->setAutoAllowed();

  parameters_[CbcParam::DIVEOPT]->setup(
    "diveO!pt", "Diving options", -1, 20,
    "If >2 && <=8 then modify diving options -	 \n\t3 only at root "
    "and if no solution,	 \n\t4 only at root and if this heuristic has "
    "not got solution,	 \n\t5 decay only if no solution,	 \n\t6 "
    "if depth <3 or decay,	 \n\t7 run up to 2 times if solution found 4 "
    "otherwise,	 \n\t8 fire at every node until first incumbent then "
    "revert to default d^2/2^d schedule (aggressive feasibility mode),	 "
    "\n\t>10 All only at root (DivingC normal as "
    "value-10),	 \n\t>20 All with value-20).",
    CoinParam::displayPriorityLow);

  parameters_[CbcParam::DIVEMAXITERTREE]->setup(
    "diveMaxIterT!ree", "Simplex iteration limit for a dive in the tree",
    0, COIN_INT_MAX,
    "Each diving heuristic stops a dive in the tree after this many simplex "
    "iterations. The default, auto, uses max(10000, 2*rows+columns) of the "
    "preprocessed problem. Not applied with rootHeurSchedule. The value "
    "used is logged.",
    CoinParam::displayPriorityLow);
  parameters_[CbcParam::DIVEMAXITERTREE]->setAutoAllowed();

  parameters_[CbcParam::DIVEMAXITERROOT]->setup(
    "diveMaxIterR!oot", "Simplex iteration limit for a dive at the root",
    0, COIN_INT_MAX,
    "Each diving heuristic stops a dive at the root after this many simplex "
    "iterations. The default, auto, uses max(40000, 8*rows+4*columns) of "
    "the preprocessed problem. Not applied with rootHeurSchedule. The value "
    "used is logged.",
    CoinParam::displayPriorityLow);
  parameters_[CbcParam::DIVEMAXITERROOT]->setAutoAllowed();

  parameters_[CbcParam::DIVEOPTSOLVES]->setup(
    "diveS!olves", "Diving solve option", -1, 200000,
    "If >0 then do up to this many solves. However, the last digit is "
    "ignored and used for extra options: 1-3 enables fixing of satisfied "
    "integer variables (but not at bound), where 1 switches this off for "
    "that dive if the dive goes infeasible, and 2 switches it off "
    "permanently if the dive goes infeasible.",
    CoinParam::displayPriorityLow);

  parameters_[CbcParam::DUMMY]->setup(
    "sleep", "for debug", 0, 9999,
    "If passed to solver from ampl, then ampl will wait so that you can copy "
    ".nl file for debug.",
    CoinParam::displayPriorityNone);

  parameters_[CbcParam::EXPERIMENT]->setup(
    "exper!iment", "Whether to use testing features", -1, 200000,
    "Defines how adventurous you want to be in using new ideas. 0 then no "
    "new ideas, 1 fairly sensible, 2 a bit dubious, 3 you are on your own!",
    CoinParam::displayPriorityLow);

  parameters_[CbcParam::EXTRA1]->setup(
    "extra1", "Extra integer parameter 1", -COIN_INT_MAX, COIN_INT_MAX,
    "", CoinParam::displayPriorityLow);

  parameters_[CbcParam::EXTRA2]->setup(
    "extra2", "Extra integer parameter 2", -COIN_INT_MAX, COIN_INT_MAX,
    "", CoinParam::displayPriorityLow);

  parameters_[CbcParam::EXTRA3]->setup(
    "extra3", "Extra integer parameter 3", -COIN_INT_MAX, COIN_INT_MAX,
    "", CoinParam::displayPriorityLow);

  parameters_[CbcParam::EXTRA4]->setup(
    "extra4", "Extra integer parameter 4", -COIN_INT_MAX, COIN_INT_MAX,
    "", CoinParam::displayPriorityLow);

  parameters_[CbcParam::EXTRAVARIABLES]->setup(
    "extraV!ariables", "Allow creation of extra integer variables",
    -COIN_INT_MAX, COIN_INT_MAX,
    "Switches on a trivial re-formulation that introduces extra integer "
    "variables to group together variables with same cost.",
    CoinParam::displayPriorityLow);

  parameters_[CbcParam::FEASIBILITYJUMPEFFORT]->setup(
    "feasibilityJumpEffort",
    "Fixed iteration budget for Feasibility Jump (0 = use NNZ-scaled)",
    0, COIN_INT_MAX,
    "Fixed effort budget (deterministic iteration units) for a single "
    "Feasibility Jump call. When set to 0 (default), the budget is "
    "computed as NNZ * feasibilityJumpEffortMult, scaling with problem "
    "size. Set to a positive value to use a fixed budget (useful for "
    "benchmarks comparing fewer/longer calls against more/shorter ones).",
    CoinParam::displayPriorityLow);

  parameters_[CbcParam::FEASIBILITYJUMPEFFORTMULT]->setup(
    "feasibilityJumpEffortMult",
    "NNZ multiplier for Feasibility Jump effort budget",
    0, 100000,
    "When feasibilityJumpEffort is 0, the effort budget is computed as "
    "NNZ * this multiplier. Default: 1024 (same as HiGHS). "
    "Larger values give FJ more iterations per call on harder instances.",
    CoinParam::displayPriorityLow);

  parameters_[CbcParam::FEASIBILITYJUMPMAXSOL]->setup(
    "feasibilityJumpMaxSol",
    "Stop Feasibility Jump after finding this many solutions in one call",
    0, COIN_INT_MAX,
    "The Feasibility Jump heuristic stops as soon as it has found this "
    "many integer-feasible solutions in a single call. "
    "Default: 1 (stop after the first solution).",
    CoinParam::displayPriorityLow);

  parameters_[CbcParam::FEASIBILITYJUMPSTALL]->setup(
    "feasibilityJumpStall",
    "NNZ multiplier for stall-based early termination (0 = disable)",
    0, 100000,
    "Terminate Feasibility Jump when effort since last improvement exceeds "
    "NNZ * this multiplier. Default: 256 (same as HiGHS). "
    "Prevents wasting time when FJ is stuck in a local minimum. "
    "Set to 0 to disable stall-based termination.",
    CoinParam::displayPriorityLow);

  parameters_[CbcParam::FEASIBILITYJUMPDEPTH]->setup(
    "feasibilityJumpDepth",
    "Run FJ every N levels in the tree (0 = root only)",
    0, 1000,
    "Controls how often FJ runs during branch-and-bound. Default: 0 "
    "(root only). When set to N > 0, FJ also runs at tree nodes whose "
    "depth is a multiple of N (e.g. 6 means depth 6, 12, 18...), each "
    "time seeded from that node's own fractional LP solution -- a "
    "genuinely different point from any earlier call, which is what "
    "makes repeated FJ calls worthwhile. Uses 1/4 of the root effort "
    "budget per tree node call.",
    CoinParam::displayPriorityLow);

  parameters_[CbcParam::FEASIBILITYJUMPONLYNOSOL]->setup(
    "feasibilityJumpOnlyNoSol",
    "Only run FJ while CBC has no incumbent solution yet (0/1)",
    0, 1,
    "When 1 (default), Feasibility Jump is skipped entirely once CBC "
    "already has at least one incumbent (from any source: another "
    "heuristic, a MIP start, or branch-and-bound). Repeated FJ calls are "
    "most valuable for producing the very first incumbent; once one "
    "exists they mostly add overhead relative to other cut/heuristic "
    "work. Set to 0 to also let FJ try to improve on an existing "
    "incumbent, e.g. to test whether that is worthwhile.",
    CoinParam::displayPriorityLow);

  parameters_[CbcParam::FEASIBILITYJUMPMAXCALLS]->setup(
    "feasibilityJumpMaxCalls",
    "Cap on the total number of separate FJ calls for the whole solve (0 = unlimited)",
    0, COIN_INT_MAX,
    "Caps how many times Feasibility Jump is invoked in total, across "
    "the root-after-cuts and tree trigger points (plus the FPump-failure "
    "fallback, see feasibilityJumpAfterFPump). Each invocation is always "
    "seeded from a genuinely new fractional solution (a different cut "
    "round or tree node), never a repeat on an unchanged point. "
    "Default: 0 (unlimited). Combine with "
    "feasibilityJumpEffort/feasibilityJumpEffortMult to explore the "
    "tradeoff between calling FJ fewer times with a bigger budget each "
    "vs. more times with a smaller budget each.",
    CoinParam::displayPriorityLow);

  parameters_[CbcParam::FEASIBILITYJUMPAFTERFPUMP]->setup(
    "feasibilityJumpAfterFPump",
    "Fall back to Feasibility Jump when FPump fails to find a solution (0/1/2)",
    0, 2,
    "0: Feasibility Jump never runs as a fallback for FPump (it may "
    "still run standalone per feasibilityJump). "
    "1: Feasibility Jump still runs standalone per feasibilityJump "
    "*and* is automatically tried right after Feasibility Pump fails "
    "to find any feasible solution (only while CBC still has no "
    "incumbent at all). "
    "2 (default): Feasibility Jump is *not* registered as a standalone "
    "heuristic at all -- it only ever runs as this FPump-failure "
    "fallback, i.e. 'run FJ only if FPump fails'. This ordering (FPump "
    "first, FJ only as rescue) was found to find a feasible solution "
    "on more root-node instances than running FJ standalone first (as "
    "mode 1 does), at the cost of a somewhat worse average gap on "
    "instances both approaches solve -- see ROOT-FIXTURES.md. Use 1 "
    "to restore the older FJ-runs-first behavior, e.g. to isolate "
    "FPump's own behavior or when FJ's cheap, eager first attempt is "
    "specifically wanted regardless of FPump's outcome.",
    CoinParam::displayPriorityLow);

  parameters_[CbcParam::KERNELPUMPLAYERS]->setup(
    "kernelPumpLayers", "Distance-to-integrality layers of the Kernel Pump",
    1, 1000,
    "The binaries are split into at most this many plus one layers, each "
    "split by reduced-cost sign: the first group is the initial kernel and "
    "the others are the buckets.",
    CoinParam::displayPriorityLow);

  parameters_[CbcParam::KERNELPUMPPASSES]->setup(
    "kernelPumpPasses", "Feasibility Pump passes per Kernel Pump subproblem",
    1, 100000, "", CoinParam::displayPriorityLow);

  parameters_[CbcParam::KERNELPUMPREFINE]->setup(
    "kernelPumpRefine", "Enlarge the initial kernel until its LP is feasible (0/1)",
    0, 1, "", CoinParam::displayPriorityLow);

  parameters_[CbcParam::KERNELPUMPONLYNOSOL]->setup(
    "kernelPumpOnlyNoSol", "Only run the Kernel Pump while there is no solution (0/1)",
    0, 1, "", CoinParam::displayPriorityLow);

  parameters_[CbcParam::KERNELPUMPMAXCALLS]->setup(
    "kernelPumpMaxCalls", "Maximum number of Kernel Pump runs (0: unlimited)",
    0, COIN_INT_MAX,
    "Root runs are already limited to one per moment in kernelPumpRootPlaces.",
    CoinParam::displayPriorityLow);

  parameters_[CbcParam::FPUMPITS]->setup(
    "passF!easibilityPump", "How many passes in feasibility pump", 0, 10000,
    "This fine tunes the Feasibility Pump heuristic by doing more or fewer "
    "passes.");

  parameters_[CbcParam::FPUMPTUNE]->setup(
    "pumpT!une", "Dubious ideas for feasibility pump", 0, 1000000000,
    "This fine tunes Feasibility Pump     \n\t>=10000000 use as objective "
    "weight switch     \n\t>=1000000 use as accumulate switch     \n\t>=1000 "
    "use index+1 as number of large loops     \n\t==100 use objvalue "
    "+0.05*fabs(objvalue) as cutoff OR fakeCutoff if set     \n\t%100 == "
    "10,20 affects how each solve is done     \n\t1 == fix ints at bounds, 2 "
    "fix all integral ints, 3 and continuous at bounds. If accumulate is on "
    "then after a major pass, variables which have not moved are fixed and a "
    "small branch and bound is tried.");

  parameters_[CbcParam::FPUMPTUNE2]->setup(
    "moreT!une", "Yet more dubious ideas for feasibility pump", 0, 100000000,
    "Yet more ideas for Feasibility Pump     \n\t/100000 == 1 use box "
    "constraints and original obj in cleanup     \n\t/10000 == 1 use true "
    "objective more \n\t/1000 == 1 Pump will "
    "run twice if no solution found     \n\t/1000 == 2 Pump will only run "
    "after root cuts if no solution found     \n\t/1000 >10 as above but "
    "even if solution found     \n\t/100 == 1,3.. exact 1.0 for objective "
    "values     \n\t/100 == 2,3.. allow more iterations per pass     \n\t n "
    "fix if value of variable same for last n iterations.",
    CoinParam::displayPriorityNone);

  parameters_[CbcParam::HEUROPTIONS]->setup(
    "hOp!tions", "Heuristic options", -COIN_INT_MAX, COIN_INT_MAX,
    "Value 1 stops heuristics immediately if the allowable gap has been "
    "reached. Other values are for the feasibility pump - 2 says do exact "
    "number of passes given, 4 only applies if an initial cutoff has been "
    "given and says relax after 50 passes, while 8 will adapt the cutoff rhs "
    "after the first solution if it looks as if the code is stalling.",
    CoinParam::displayPriorityLow);

  parameters_[CbcParam::LOGLEVEL]->setup(
    "log!Level", "Level of detail in CBC output.", -1, 999999,
    "If set to 0 then there should be no output in normal circumstances. A "
    "value of 1 is probably the best value for most uses, while 2 and 3 give "
    "more information.");

  parameters_[CbcParam::LPLOGLEVEL]->setup(
    "lplog!Level", "Level of detail in LP solver output.", -1, 999999,
    "If set to 0 then there should be no output in normal circumstances. A "
    "value of 1 is probably the best value for most uses, while 2 and 3 give "
    "more information.");

  parameters_[CbcParam::FLUSHPERNEWLINE]->setup(
    "flushPerNewLine", "Flush output after every message line.", 0, 1,
    "When set to 1 (default), each output line is flushed immediately. "
    "This is already the default behaviour of CoinMessageHandler (which calls "
    "fflush after every CoinMessageEol). Setting to 0 is reserved for future "
    "use to allow batching of output for performance in non-interactive "
    "scenarios.",
    CoinParam::displayPriorityHigh);

  parameters_[CbcParam::USEUTF8]->setup(
    "useUTF8", "Use UTF-8 characters in output.", -1, 1,
    "Controls whether UTF-8 characters (∈, κ, —) are used in solver output. "
    "-1 (default) auto-detects from the locale (LANG/LC_ALL environment "
    "variables). 0 forces ASCII-only output. 1 forces UTF-8 output.",
    CoinParam::displayPriorityHigh);

  parameters_[CbcParam::COMPACTTABLES]->setup(
    "compactTables", "Use compact (borderless) table style in output.", 0, 1,
    "Controls the table style used for progress tables (LP relaxation, "
    "preprocessing, feasibility pump, cut generation, branch-and-bound). "
    "1 (default) uses a compact style: no column borders, "
    "columns separated by spaces, and a single thin rule under the header "
    "(a continuous line in UTF-8 mode, per-column dashes in ASCII mode). "
    "0 uses the full bordered box-drawing style.",
    CoinParam::displayPriorityHigh);

  parameters_[CbcParam::LPITERFREQ]->setup(
    "lpIterFreq", "Print LP progress every N iterations (0 = disabled).", 0,
    COIN_INT_MAX,
    "When solving the LP relaxation at the root node, print a progress "
    "row every N iterations. Set to 0 to disable iteration-based printing. "
    "Use lpTimeFreq for time-based printing.",
    CoinParam::displayPriorityHigh);

  parameters_[CbcParam::FPUMPPASSFREQ]->setup(
    "fpumpPassFreq",
    "Print feasibility pump progress every N passes (0 = disabled).",
    0, 1000000, "", CoinParam::displayPriorityLow);

  parameters_[CbcParam::MAXHOTITS]->setup(
    "hot!StartMaxIts", "Maximum iterations on hot start",
    0, COIN_INT_MAX);

  parameters_[CbcParam::MAXSAVEDSOLS]->setup(
    "maxSaved!Solutions", "Maximum number of solutions to save", 0,
    COIN_INT_MAX, "Number of solutions to save.");

  parameters_[CbcParam::MAXSLOWCUTS]->setup(
    "slow!cutpasses", "Maximum number of rounds for slower cut generators",
    -1, COIN_INT_MAX,
    "Some cut generators are fairly slow - this limits the number of times "
    "they are tried. The cut generators identified as 'may be slow' at "
    "present are Lift and project cuts and both versions of Reduce and Split "
    "cuts.");

  parameters_[CbcParam::MOREMOREMIPOPTIONS]->setup(
    "more2!MipOptions", "More more dubious options for mip", -1, COIN_INT_MAX,
    "", CoinParam::displayPriorityNone);
  parameters_[CbcParam::MOREMOREMIPOPTIONS]->appendKwd("off#No extra mip options", 0);
  parameters_[CbcParam::MOREMOREMIPOPTIONS]->appendKwd("nodezero1#More strong branching at root node", 8192);
  parameters_[CbcParam::MOREMOREMIPOPTIONS]->appendKwd("nodezero2#More strong branching at root node - more", 16384);
  parameters_[CbcParam::MOREMOREMIPOPTIONS]->appendKwd("nodezero3#More strong branching at root node - yet more", 24578);
  parameters_[CbcParam::MOREMOREMIPOPTIONS]->appendKwd("lagrangean1#lagrangean cuts at end of root cuts", 234881024);
  parameters_[CbcParam::MOREMOREMIPOPTIONS]->appendKwd("lagrangean2#lagrangean cuts at end of root cuts", 268435456);
  parameters_[CbcParam::MOREMOREMIPOPTIONS]->appendKwd("lessused#less used cuts at beginning of root cuts", 536870912);
  parameters_[CbcParam::MOREMOREMIPOPTIONS]->appendKwd("adaptiveCutSkip#Adaptive root cut-generator skip, on by default since the 2026-09 mip-sanity-data sweep (see CbcModel::setCutGeneratorAdaptiveSkip())", 4194304);
  parameters_[CbcParam::MULTIPLEROOTS]->setup(
    "multiple!RootPasses",
    "Do multiple root passes to collect cuts and solutions", 0, COIN_INT_MAX,
    "Solve (in parallel, if enabled) the root phase this number of times, "
    "each with its own different seed, and collect all solutions and cuts "
    "generated. The actual format is aabbcc where aa is the number of extra "
    "passes; if bb is non zero, then it is number of threads to use "
    "(otherwise uses threads setting); and cc is the number of times to do "
    "root phase. The solvers do not interact with each other.  However if "
    "extra passes are specified then cuts are collected and used in later "
    "passes - so there is interaction there. Some parts of this "
    "implementation have their origin in idea of Andrea Lodi, Matteo "
    "Fischetti, Michele Monaci, Domenico Salvagnin, and Andrea Tramontani.",
    CoinParam::displayPriorityHigh);

  parameters_[CbcParam::ODDWEXTMETHOD]->setup(
    "oddwext!method",
    "Strategy used to search for wheel centers for the cuts found by Odd "
    "Wheel Cut Separation routine",
    0, 2,
    "Sets the method used in the extension module of Odd Wheel Cut "
    "Separation routine: 0=no extension; 1=one variable; 2=clique");

  parameters_[CbcParam::OPTIONS]->setup(
    "option!s", "Fine tuning of specialOptions", 0, COIN_INT_MAX,
    "If set Or's with specialOptions just before entering branchAndBound.",
    CoinParam::displayPriorityLow);
#ifdef CBC_TRY_SCIP
  parameters_[CbcParam::OPTIONS]->appendKwd("usescip#use Scip after root cuts", 16384);
  parameters_[CbcParam::OPTIONS]->appendKwd("onlyscip#use Scip but not root cuts", 16384 | 134217728);
#endif

  parameters_[CbcParam::OUTPUTFORMAT]->setup(
    "output!Format", "Which output format to use", 1, 6,
    "Normally export will be done using normal representation for numbers "
    "and two values per line.  You may want to do just one per line (for "
    "grep or suchlike) and you may wish to save with absolute accuracy using "
    "a coded version of the IEEE value. A value of 2 is normal. Otherwise, "
    "odd values give one value per line, even values two.  Values of 1 and 2 "
    "give normal format, 3 and 4 give greater precision, 5 and 6 give IEEE "
    "values.  When exporting a basis, 1 does not save values, 2 saves "
    "values, 3 saves with greater accuracy and 4 saves in IEEE format.");

  parameters_[CbcParam::PRINTOPTIONS]->setup(
    "pO!ptions", "Dubious print options", 0, COIN_INT_MAX,
    "If this is greater than 0 then presolve will give more information and "
    "branch and cut will give statistics");

  parameters_[CbcParam::PROCESSTUNE]->setup(
    "tune!PreProcess", "Dubious tuning parameters for preprocessing", 0,
    COIN_INT_MAX,
    "Format aabbcccc - \n If aa then this is number of major passes (i.e. "
    "with presolve) \n If bb and bb>0 then this is number of minor passes "
    "(if unset or 0 then 10) \n cccc is bit set \n 0 - 1 Heavy probing \n 1 "
    "- 2 Make variables integer if possible (if obj value)\n 2 - 4 As above "
    "but even if zero objective value\n 7 - 128 Try and create cliques\n 8 - "
    "256 If all +1 try hard for dominated rows\n 9 - 512 Even heavier "
    "probing \n 10 - 1024 Use a larger feasibility tolerance in presolve\n "
    "11 - 2048 Try probing before creating cliques\n 12 - 4096 Switch off "
    "duplicate column checking for integers \n 13 - 8192 Allow scaled "
    "duplicate column checking \n \n     Now aa 99 has special meaning i.e. "
    "just one simple presolve.",
    CoinParam::displayPriorityLow);
  parameters_[CbcParam::PROCESSTUNE]->appendKwd("heavy!Probing#Do more probing", 7);
  parameters_[CbcParam::PROCESSTUNE]->appendKwd("heavier!Probing#Do yet more probing", 519);

  parameters_[CbcParam::ROOTHEURSCHED]->setup(
    "rootHeur!Schedule",
    "Enable two-phase parallel root heuristic schedule", 0, 1,
    "When set to 1, replaces the default root heuristic execution with a "
    "two-phase parallel schedule. Phase 1 runs optimized diving configurations "
    "in parallel (stops on first feasible solution). Phase 2 runs improvement "
    "heuristics (RINS, etc.) on the found solution. Use with -threads to set "
    "the number of parallel threads.",
    CoinParam::displayPriorityHigh);

  parameters_[CbcParam::RANDOMSEED]->setup(
    "randomC!bcSeed", "Random seed for Cbc", -1, COIN_INT_MAX,
    "Allows initialization of the random seed for pseudo-random numbers used "
    "in heuristics such as the Feasibility Pump to decide whether to round "
    "up or down. The special value of 0 lets Cbc use the time of the day for "
    "the initial seed.");

  parameters_[CbcParam::STRONGBOOSTROWS]->setup(
    "strongBoostR!ows", "Row count below which strong branching is boosted",
    0, COIN_INT_MAX,
    "In the top few levels of the tree, strong branching looks at 3 times "
    "as many candidates, and at the root 18 times as many, when the problem "
    "has fewer than this many rows or fewer than strongBoostSize rows plus "
    "columns. 0 for both turns the boost off; a very large value applies it "
    "always.",
    CoinParam::displayPriorityLow);

  parameters_[CbcParam::STRONGBOOSTSIZE]->setup(
    "strongBoostS!ize",
    "Rows plus columns below which strong branching is boosted", 0,
    COIN_INT_MAX,
    "See strongBoostRows: the boost applies when rows < strongBoostRows or "
    "rows+columns < this value.",
    CoinParam::displayPriorityLow);

  parameters_[CbcParam::STRONGSTRATEGY]->setup(
    "expensive!Strong", "Whether to do even more strong branching", 0,
    COIN_INT_MAX,
    "Strategy for extra strong branching. 0 is normal strong branching. 1, "
    "2, 4, and 6 does strong branching on all fractional variables if at the "
    "root node (1), at depth less than modifier (2), objective equals best "
    "possible (4), or at depth less than modifier and objective equals best "
    "possible (6). 11, 12, 14, and 16 are like 1, 2, 4, and 6, "
    "respecitively, but do strong branching on all integer (incl. "
    "non-fractional) variables. Values >= 100 are used to specify a depth "
    "limit (value/100), otherwise 5 is used. If the values >= 100, then "
    "above rules are applied to value%100.",
    CoinParam::displayPriorityNone);

  parameters_[CbcParam::TESTOSI]->setup("testO!si", "Test OsiObject stuff",
    -1, COIN_INT_MAX, "",
    CoinParam::displayPriorityNone);

#ifdef CBC_THREAD
  parameters_[CbcParam::THREADS]->setup(
    "thread!s", "Number of threads to try and use", -100, 100000,
    "To use multiple threads, set threads to number wanted.  It may be "
    "better to use one or two more than number of cpus available.  If 100+n "
    "then n threads and search is repeatable (maybe be somewhat slower), if "
    "200+n use threads for root cuts, 400+n threads used in sub-trees.",
    CoinParam::displayPriorityLow);
#endif

  parameters_[CbcParam::USERCBC]->setup(
    "userCbc", "Hand coded Cbc stuff", 0, COIN_INT_MAX,
    "There are times (e.g., when using AMPL interface) when you may wish to "
    "do something unusual.  Look for USERCBC in main driver and modify "
    "sample code.",
    CoinParam::displayPriorityNone);

  parameters_[CbcParam::VERBOSE]->setup(
    "verbose", "Switches on longer help on single ?", 0, 15,
    "Set to 1 to get short help with ? list, 2 to get long help.",
    CoinParam::displayPriorityNone);

  parameters_[CbcParam::VUBTRY]->setup(
    "vub!heuristic", "Type of VUB heuristic", -2, 20,
    "This heuristic tries to fix some integer variables.",
    CoinParam::displayPriorityNone);

  parameters_[CbcParam::ZEROHALFROWMAXFRACTIONALCOUNT]->setup(
    "zeroHalfRowMax!FractionalCount",
    "Skip ZeroHalf rows whose fractional count exceeds this threshold", -1, COIN_INT_MAX,
    "If nonnegative, ZeroHalf skips any candidate row whose number of fractional "
    "variables in the current LP solution exceeds this threshold. Negative values "
    "disable the filter.",
    CoinParam::displayPriorityLow);

  parameters_[CbcParam::ZEROHALFROWMAXPAIRCOUNT]->setup(
    "zeroHalfRowMax!PairCount",
    "Skip ZeroHalf rows whose pair count exceeds this threshold", -1, COIN_INT_MAX,
    "If nonnegative, ZeroHalf skips any candidate row whose weakening pair count "
    "exceeds this threshold. Negative values disable the filter.",
    CoinParam::displayPriorityLow);

  parameters_[CbcParam::ZEROHALFSPARSETHRESH]->setup(
    "zeroHalfSparse!Threshold",
    "Active-node threshold for sparse ZeroHalf separation graph", -1, COIN_INT_MAX,
    "If positive, ZeroHalf will use the sparse separation-graph implementation "
    "when the number of active separator nodes exceeds this threshold. "
    "A value of 0 forces sparse mode for testing. Negative values disable "
    "threshold-based switching, but sparse mode is still used automatically "
    "when the dense graph would be unsafe.",
    CoinParam::displayPriorityLow);

  parameters_[CbcParam::ZEROHALFROOTPERIOD]->setup(
    "zeroHalfRootP!eriod", "Root round interval for ZeroHalf (0 = adaptive)",
    0, COIN_INT_MAX,
    "0 preserves existing scheduling. A positive k tries ZeroHalf at root "
    "rounds 1, 1+k, 1+2k, bypassing adaptive backoff for this generator. "
    "Shutdown rules still apply: use cutSwitchOff zeroHalf:0 to retain it "
    "after barren calls. Tree and subproblem scheduling are unchanged. "
    "Root patience, pass and time budgets still apply; the solver need not "
    "continue until the next scheduled call.",
    CoinParam::displayPriorityLow);

  parameters_[CbcParam::GOMORYLIMITROOT]->setup(
    "gomoryLimitR!oot", "Maximum length of a Gomory cut at the root",
    0, COIN_INT_MAX,
    "The longest Gomory cut (including the Lagrangean variants) generated "
    "at the root node. 0 lets the generator choose a length from the "
    "problem. The default, auto, uses 1000, or 2000 when the preprocessed "
    "problem has more than 5000 columns. An explicit value is used as it "
    "is, and also replaces the root part of cutLength.",
    CoinParam::displayPriorityLow);
  parameters_[CbcParam::GOMORYLIMITROOT]->setAutoAllowed();

  parameters_[CbcParam::TWOMIRLENGTH]->setup(
    "twoMirL!ength", "Maximum length of a TwoMir cut", 1, COIN_INT_MAX,
    "A hard ceiling on the number of nonzeros in a TwoMir cut (including "
    "the Lagrangean variants). A tableau row longer than this is not used "
    "to derive cuts, and a longer cut is discarded. It applies at the root "
    "and in the tree, on top of the generator's own limits: in the tree "
    "those are normally tighter (250), so in practice this caps root cuts. "
    "On the first root pass the limit is also bounded by the number of "
    "columns. The default, 500, is the value CglTwomir has always used.",
    CoinParam::displayPriorityLow);

  parameters_[CbcParam::CUTGATEMINCOLS]->setup(
    "cutGateMi!nCols",
    "Fewest columns for which GMI, lift-and-project and reduce2 run by default",
    0, COIN_INT_MAX,
    "GMICuts, liftAndProjectCuts and reduce2AndSplitCuts default to root. "
    "That default is turned off when the preprocessed problem has fewer "
    "than this many columns, or at least cutGateMaxCols columns. Setting "
    "one of those generators explicitly (for example on or ifmove) is not "
    "affected.",
    CoinParam::displayPriorityLow);

  parameters_[CbcParam::CUTGATEMAXCOLS]->setup(
    "cutGateMa!xCols",
    "Column count from which GMI, lift-and-project and reduce2 are off by default",
    0, COIN_INT_MAX,
    "See cutGateMinCols: the root default of GMICuts, liftAndProjectCuts "
    "and reduce2AndSplitCuts is turned off when the preprocessed problem "
    "has at least this many columns.",
    CoinParam::displayPriorityLow);

  parameters_[CbcParam::REDSPLIT2MAXROWS]->setup(
    "reduce2MaxR!ows", "Row count from which reduce2 cuts are not used",
    0, COIN_INT_MAX,
    "reduce2AndSplitCuts is turned off, whatever its setting, when the "
    "preprocessed problem has at least this many rows. Its work array grows "
    "with the number of rows; see also reduce2MaxBuffer.",
    CoinParam::displayPriorityLow);

  parameters_[CbcParam::REDSPLIT2MAXCUTS]->setup(
    "reduce2MaxCu!ts", "Most reduce2 cuts kept per round", 1,
    COIN_INT_MAX,
    "The number of cuts reduce2AndSplitCuts may return from one call. Never "
    "more than the number computed (reduce2MaxComputed, after the "
    "reduce2MaxBuffer cap).",
    CoinParam::displayPriorityLow);

  parameters_[CbcParam::REDSPLIT2MAXCOMPUTED]->setup(
    "reduce2MaxCo!mputed", "Most reduce2 cuts computed per round", 1,
    COIN_INT_MAX,
    "The number of candidate cuts reduce2AndSplitCuts computes in one call, "
    "before choosing which to keep. Lowered further when needed so that "
    "this times the number of rows stays within reduce2MaxBuffer.",
    CoinParam::displayPriorityLow);

  parameters_[CbcParam::REDSPLIT2MAXBUFFER]->setup(
    "reduce2MaxB!uffer",
    "Memory cap for reduce2, in integers (computed cuts times rows)", 1,
    COIN_INT_MAX,
    "reduce2AndSplitCuts allocates a work array of (cuts computed) times "
    "(rows) integers. The number computed is lowered so that this product "
    "stays within this value, whatever the generator's setting. The default "
    "is about 200 MB.",
    CoinParam::displayPriorityLow);

  parameters_[CbcParam::REDSPLIT2MAXTABELEMENTS]->setup(
    "reduce2MaxT!abElements",
    "Memory cap for reduce2, in tableau elements", 1, COIN_INT_MAX,
    "reduce2AndSplitCuts builds reduced tableaux of (basic integer "
    "variables) times (nonbasic continuous variables) doubles. A call that would need a "
    "larger one generates no cuts. The default is about 200 MB.",
    CoinParam::displayPriorityLow);

  parameters_[CbcParam::REDSPLIT2TIMELIMIT]->setup(
    "reduce2T!imeLimit", "Time limit for one reduce2 call, in seconds", 0.0,
    COIN_DBL_MAX,
    "Each call of reduce2AndSplitCuts stops after this much CPU time. The "
    "limit restarts on every call.",
    CoinParam::displayPriorityLow);

  parameters_[CbcParam::GMIHOWOFTEN]->setup(
    "GMIH!owOften", "How often GMI cuts are tried in the tree", -100,
    COIN_INT_MAX,
    "The node interval given to GMICuts unless it is set to on or global. "
    "k > 0 tries every k-th node; a negative k starts at every |k|-th node "
    "and lets Cbc adjust it; -99 is root only and -100 is off. The number "
    "of tries is also limited by slowcutpasses.",
    CoinParam::displayPriorityLow);

  parameters_[CbcParam::LANDPTIMELIMIT]->setup(
    "liftT!imeLimit",
    "Total time budget for lift-and-project cuts, in seconds", 0.0,
    COIN_DBL_MAX,
    "A cumulative CPU-time budget for liftAndProjectCuts over the whole "
    "solve, not per call. Once it is spent the generator stops pivoting "
    "for the rest of the solve. The default, 1e30, is unlimited.",
    CoinParam::displayPriorityLow);

  parameters_[CbcParam::LANDPCUTTIMELIMIT]->setup(
    "liftC!utTimeLimit",
    "Time limit for one lift-and-project cut, in seconds", 0.0,
    COIN_DBL_MAX,
    "Caps the pivot search for a single liftAndProjectCuts cut, so that one "
    "candidate cannot use the whole of liftTimeLimit. The default, 1e30, is "
    "unlimited.",
    CoinParam::displayPriorityLow);

  parameters_[CbcParam::LANDPMAXCUTSPERROUND]->setup(
    "liftM!axCutsPerRound", "Most lift-and-project cuts per round", 1,
    COIN_INT_MAX,
    "The number of cuts liftAndProjectCuts may generate in one call.",
    CoinParam::displayPriorityLow);

  parameters_[CbcParam::CUTFILTERMINCOLS]->setup(
    "cutFilterMinCo!ls",
    "Fewest columns for which new cuts are filtered for parallelism",
    0, COIN_INT_MAX,
    "Each round of Gomory, MIR, TwoMir, GMI, lift-and-project, reduce2 and "
    "probing cuts is passed through a cut pool that drops a cut too "
    "parallel to a stronger one (see cutFilterMaxParallelism). The filter "
    "is skipped on problems with fewer than this many columns, where the "
    "extra LP rows are cheap.",
    CoinParam::displayPriorityLow);

  parameters_[CbcParam::CUTFILTERMINELEMENTS]->setup(
    "cutFilterMinE!lements",
    "Most matrix nonzeroes for which new cuts are not filtered",
    0, COIN_INT_MAX,
    "Like cutFilterMinCols, but by matrix size: the cut filter is skipped "
    "when the problem has at most this many nonzeroes. The default, 0, "
    "disables this test.",
    CoinParam::displayPriorityLow);

  parameters_[CbcParam::CUTFILTERMINCANDIDATES]->setup(
    "cutFilterMinCa!ndidates",
    "Fewest new cuts in a round for which they are filtered",
    0, COIN_INT_MAX,
    "A round of cuts from one generator is only filtered for parallelism "
    "if it produced at least this many cuts.",
    CoinParam::displayPriorityLow);

  parameters_[CbcParam::CUTFILTERMAXPARALLELISM]->setup(
    "cutFilterMa!xParallelism",
    "Parallelism above which the cut filter drops the weaker cut", 0.0, 1.0,
    "Two cuts whose normalised coefficient vectors have a dot product above "
    "this value are treated as parallel, and only the one that is more "
    "violated by the LP solution is kept. 1 keeps everything but exact "
    "duplicates; lower values filter more aggressively.",
    CoinParam::displayPriorityLow);

  parameters_[CbcParam::CLIQUEFILTERMINCOLS]->setup(
    "cliqueFilterMinCo!ls",
    "Fewest columns for which clique cuts are filtered",
    0, COIN_INT_MAX,
    "The clique, odd-wheel and implied-clique cut generators pass their "
    "cuts through a cut pool that keeps, for each column, only the "
    "best-scoring cuts containing it (and, see "
    "cliqueFilterMaxParallelism, can also drop near-parallel cuts). Both "
    "filters are skipped on problems with fewer than this many columns, "
    "where the extra LP rows are cheap. Exact duplicates are always "
    "removed. This is separate from the cutFilter* parameters, which "
    "apply to the other generators.",
    CoinParam::displayPriorityLow);

  parameters_[CbcParam::CLIQUEFILTERMINCANDIDATES]->setup(
    "cliqueFilterMinCa!ndidates",
    "Fewest clique cuts in a call for which they are filtered",
    0, COIN_INT_MAX,
    "A call of the clique or odd-wheel cut generator only filters its "
    "cuts if it found at least this many. With fewer, the filter almost "
    "never removes anything but still costs the scoring. Not used by "
    "impliedCliqueCuts, which does not know its cut count in advance.",
    CoinParam::displayPriorityLow);

  parameters_[CbcParam::CLIQUEFILTERMAXPARALLELISM]->setup(
    "cliqueFilterMa!xParallelism",
    "Parallelism above which the clique cut filter drops the weaker cut",
    0.0, 1.0,
    "Like cutFilterMaxParallelism, for the clique, odd-wheel and "
    "implied-clique cut generators. The default, 1, turns this filter "
    "off: a sweep of 0.1 to 0.9 found no value that paid off for these "
    "cuts.",
    CoinParam::displayPriorityLow);

  parameters_[CbcParam::CUTPASSMULTIPLIER]->setup(
    "cutPass!Ratio",
    "Relative multiplier for the root cut passes budget",
    0.0, 100.0,
    "Scales the resolved root cut pass budget by this factor (e.g. 1.5 runs 1.5x passes, 0.8 runs 0.8x passes).");

  parameters_[CbcParam::MINDROPMULTIPLIER]->setup(
    "minDrop!Ratio",
    "Relative multiplier for the minimum drop threshold",
    0.0, 1.0e10,
    "Scales the minimum drop threshold by this factor (e.g. 0.5 lowers minDrop to allow more passes).");

  parameters_[CbcParam::CUTSKIPMINTRIES]->setup(
    "cutSkipMinT!ries",
    "Root passes before an idle cut generator may be skipped",
    1, COIN_INT_MAX,
    "With the adaptive root cut-generator skip on (more2MipOptions "
    "keyword adaptiveCutSkip, the default), a generator that keeps "
    "producing no cuts at the root is skipped for a while and then "
    "retried. It is only considered for skipping from this root pass on.",
    CoinParam::displayPriorityLow);

  parameters_[CbcParam::CUTSKIPMISSTHRESHOLD]->setup(
    "cutSkipMis!sThreshold",
    "Consecutive barren root passes before a cut generator is skipped",
    1, COIN_INT_MAX,
    "See cutSkipMinTries: a generator is skipped once this many of its "
    "consecutive root calls have produced no cut. Any cut resets the "
    "count and the backoff.",
    CoinParam::displayPriorityLow);

  parameters_[CbcParam::CUTSKIPINITIALPERIOD]->setup(
    "cutSkipI!nitialPeriod",
    "Root passes an idle cut generator is first skipped for",
    1, COIN_INT_MAX,
    "See cutSkipMinTries: the first backoff lasts this many passes. Each "
    "further barren retry doubles it, up to cutSkipMaxPeriod.",
    CoinParam::displayPriorityLow);

  parameters_[CbcParam::CUTSKIPMAXPERIOD]->setup(
    "cutSkipMa!xPeriod",
    "Most root passes an idle cut generator is skipped for",
    1, COIN_INT_MAX,
    "See cutSkipInitialPeriod.",
    CoinParam::displayPriorityLow);

  parameters_[CbcParam::SPPGRASPTHREADS]->setup(
    "sppGraspThreads", "Maximum concurrent SppGrasp restarts at root",
    0, COIN_INT_MAX,
    "1 (default) runs one search. 0 uses all configured CBC threads; "
    "larger values cap the number of restarts by the CBC thread count. "
    "This applies only at root, outside other parallel heuristic batches. "
    "The best real-feasible result is returned. The regular work limit "
    "applies to each restart; an explicit total-work budget is shared.",
    CoinParam::displayPriorityLow);

  parameters_[CbcParam::SPPGRASPNOIMPROVE]->setup(
    "sppGraspNoImp!rove",
    "LNS iterations without improvement before sppGrasp stops", 0,
    COIN_INT_MAX,
    "Each call of the sppGrasp heuristic stops its large neighbourhood "
    "search after this many iterations without a new best solution (or on "
    "sppGraspWork). 0 means no limit.",
    CoinParam::displayPriorityLow);

  parameters_[CbcParam::SPPGRASPITERATIONS]->setup(
    "sppGraspIterations",
    "Maximum LNS iterations per standalone SppGrasp restart",
    0, COIN_INT_MAX,
    "Limits the standalone doSppGrasp action. Each restart can perform at "
    "most this many LNS iterations; the work, no-improvement and time limits "
    "can stop it earlier.",
    CoinParam::displayPriorityLow);

  parameters_[CbcParam::SPPGRASPFPUMP]->setup(
    "sppGraspFpump", "Feasibility Pump policy when SppGrasp applies",
    "auto: restore the historical behavior (switch FPump off for native "
    "singleton-slack SPP unless explicitly set by the user).\n"
    "  on (default): keep the configured FPump setting; do not disable it automatically.\n"
    "  after: disable FPump only after original-model SppGrasp returns a "
    "real-feasible improving solution. Explicit -feas always takes precedence.",
    CoinParam::displayPriorityLow);
  parameters_[CbcParam::SPPGRASPFPUMP]->appendKwd("auto", CbcParameters::SppFpumpAuto);
  parameters_[CbcParam::SPPGRASPFPUMP]->appendKwd("on", CbcParameters::SppFpumpOn);
  parameters_[CbcParam::SPPGRASPFPUMP]->appendKwd("after", CbcParameters::SppFpumpAfter);
  parameters_[CbcParam::SPPGRASPFPUMP]->setDefault("on");

  parameters_[CbcParam::SPPGRASPROOTSEQUENCE]->setup(
    "sppGraspRootSequence", "Experimental root ordering for SppGrasp and FPump",
    "legacy: preserve the original-model SppGrasp path and existing FPump policy.\n"
    "  spp-fpump: at root, try SppGrasp, then FPump even if a solution exists.\n"
    "  spp-fpump-if-no-feasible: at root, try SppGrasp, then FPump only if "
    "no feasible incumbent exists.\n"
    "  fpump-spp: at root, try FPump first, then SppGrasp seeded from the "
    "best incumbent, if any.\n"
    "  fpump-spp-guide: like fpump-spp, but if no incumbent exists, use "
    "FPump's retained least-fractional rounded attempt as a soft SppGrasp "
    "LP-value guide only when its source LP point was less fractional than "
    "the captured root LP point.\n"
    "  spp-fpump-staged: run a short original-model SppGrasp pass, let the "
    "root LP/cuts and configured FPump calls proceed, then run one SppGrasp "
    "improvement pass after root cuts using the remaining sppGraspWork "
    "budget.\n"
    "  spp-fpump-upfront: cap the original-model pass at sppGraspWork and "
    "do not register another root SppGrasp call.\n"
    "  spp-fpump-short: cap the original-model pass at the configured "
    "sppGraspStageFirstPercent share and do not register another root "
    "SppGrasp call.\n"
    "The staged, upfront, and short-effort modes keep the original-model "
    "pass; other explicit root orderings skip it unless "
    "-sppGraspRootKeepOriginal is on. Explicit -feas settings are honored.",
    CoinParam::displayPriorityLow);
  parameters_[CbcParam::SPPGRASPROOTSEQUENCE]->appendKwd("legacy", CbcParameters::SppSeqLegacy);
  parameters_[CbcParam::SPPGRASPROOTSEQUENCE]->appendKwd("spp-fpump", CbcParameters::SppSeqSppFpump);
  parameters_[CbcParam::SPPGRASPROOTSEQUENCE]->appendKwd(
    "spp-fpump-if-no-feasible", CbcParameters::SppSeqSppFpumpIfNoFeasible);
  parameters_[CbcParam::SPPGRASPROOTSEQUENCE]->appendKwd("fpump-spp", CbcParameters::SppSeqFpumpSpp);
  parameters_[CbcParam::SPPGRASPROOTSEQUENCE]->appendKwd(
    "fpump-spp-guide", CbcParameters::SppSeqFpumpSppGuide);
  parameters_[CbcParam::SPPGRASPROOTSEQUENCE]->appendKwd(
    "spp-fpump-staged", CbcParameters::SppSeqSppFpumpStaged);
  parameters_[CbcParam::SPPGRASPROOTSEQUENCE]->appendKwd(
    "spp-fpump-upfront", CbcParameters::SppSeqSppFpumpUpfront);
  parameters_[CbcParam::SPPGRASPROOTSEQUENCE]->appendKwd(
    "spp-fpump-short", CbcParameters::SppSeqSppFpumpShort);
  parameters_[CbcParam::SPPGRASPROOTSEQUENCE]->setDefault("legacy");

  parameters_[CbcParam::SPPGRASPNATIVEPRELP]->setup(
    "sppGraspNativePreLp",
    "Automatically try a strictly private singleton solution before the initial LP",
    "Default auto: for supported binary minimization models, try a deterministic "
    "real-singleton completion before the initial LP. Every partitioning row "
    "must have an available column private across ALL active constraints. "
    "Validate every actual row, bound and integer value before accepting. "
    "No LP solve, artificial variables, GRASP or LNS are used in this pass. "
    "Its time counts toward the solve limit; an accepted incumbent survives "
    "an initial-LP timeout. Existing search settings are unchanged. "
    "Requires sppGrasp auto or on; custom callbacks, event handlers, cut generators, "
    "SOS/noninteger objects, pending MIP starts/hot starts, maximization and "
    "nonlegacy root sequences are conservatively skipped. "
    "Off disables completion; on is an alias for auto with the same safety "
    "checks, never a force-through override. Log level 2 reports skip reasons.",
    CoinParam::displayPriorityLow);
  parameters_[CbcParam::SPPGRASPNATIVEPRELP]->appendKwd("off", 0);
  parameters_[CbcParam::SPPGRASPNATIVEPRELP]->appendKwd("on", 1);
  parameters_[CbcParam::SPPGRASPNATIVEPRELP]->appendKwd("auto", 2);
  parameters_[CbcParam::SPPGRASPNATIVEPRELP]->setDefault("auto");

  parameters_[CbcParam::CUTSKIPMINCOLS]->setup(
    "cutSkipMinC!ols",
    "Fewest columns for which idle cut generators are skipped",
    0, COIN_INT_MAX,
    "See cutSkipMinTries: on problems with fewer columns than this, every "
    "generator is called on every root pass, since the extra LP solves "
    "are cheap there.",
    CoinParam::displayPriorityLow);

  parameters_[CbcParam::BOUNDPROPMAXROUNDS]->setup(
    "boundPropM!axRounds",
    "Maximum number of bound propagation rounds",
    1, COIN_INT_MAX,
    "Maximum number of CoinBoundPropagation rounds when "
    "boundPropLevel is 'milpbt'. Each round re-examines all rows using "
    "the bounds fixed in previous rounds; the process stops early if a round "
    "produces no new fixings. Has no effect when boundPropLevel is "
    "'fixpoint' (runs until fixpoint regardless) or 'off'/'singletons'.",
    CoinParam::displayPriorityLow);

  parameters_[CbcParam::NODEBOUNDPROPMAXDEPTH]->setup(
    "nodeBoundPropMaxD!epth",
    "Maximum tree depth at which node bound propagation is applied",
    0, COIN_INT_MAX,
    "Node bound propagation is only applied at depths up to this value. "
    "Deeper nodes skip bound propagation to reduce overhead.",
    CoinParam::displayPriorityLow);

  parameters_[CbcParam::NODEBOUNDPROPMINDEPTH]->setup(
    "nodeBoundPropMinD!epth",
    "Minimum tree depth at which node bound propagation is applied",
    0, COIN_INT_MAX,
    "Node bound propagation is only applied at depths at or above this value. "
    "Shallower nodes skip bound propagation.",
    CoinParam::displayPriorityLow);

  parameters_[CbcParam::NODEBOUNDPROPDEPTHINTERVAL]->setup(
    "nodeBoundPropDepthI!nterval",
    "Depth interval for node bound propagation",
    1, COIN_INT_MAX,
    "Node bound propagation is applied at depths that are multiples of this "
    "interval (0, interval, 2*interval, ...). For example, with interval 3 "
    "bound propagation runs at depths 0, 3, 6, 9, etc.",
    CoinParam::displayPriorityLow);
}

// ###########################################################################
// ###########################################################################

void CbcParameters::addCbcSolverBoolParams()
{
  for (int code = CbcParam::FIRSTBOOLPARAM + 1;
    code < CbcParam::LASTBOOLPARAM; code++) {
    getParam(code)->setType(CoinParam::paramKwd);
    getParam(code)->appendKwd("off", CbcParameters::ParamOff);
    getParam(code)->appendKwd("on", CbcParameters::ParamOn);
    getParam(code)->setPushFunc(CbcParamUtils::pushCbcSolverKwdParam);
  }

  parameters_[CbcParam::KNAPSACKEXTRACUTS]->setup(
    "knapsackExtra!Cuts", "Whether to add experimental root knapsack cuts",
    "When on, the existing knapsack separator also searches ratio-greedy "
    "covers and applies Souli and Gu-Nemhauser-Savelsbergh lifting at the "
    "root. The existing knapsackCuts setting controls its scheduling and can "
    "disable it entirely. Off by default; this option is experimental.",
    CoinParam::displayPriorityLow);

  parameters_[CbcParam::CPX]->setup(
    "cplex!Use", "Whether to use Cplex!",
    "If the user has Cplex, but wants to use some of Cbc's heuristics then "
    "you can!  If this is on, then Cbc will get to the root node and then "
    "hand over to Cplex.  If heuristics find a solution this can be "
    "significantly quicker.  You will probably want to switch off Cbc's cuts "
    "as Cplex thinks they are genuine constraints.  It is also probable that "
    "you want to switch off preprocessing, although for difficult problems "
    "it is worth trying both.");

  parameters_[CbcParam::DOHEURISTIC]->setup(
    "doH!euristic", "Do heuristics before any preprocessing",
    "Normally heuristics are done in branch and bound.  It may be useful to "
    "do them outside. Only those heuristics with 'both' or 'before' set will "
    "run. Doing this may also set cutoff, which can help with "
    "preprocessing.");

  parameters_[CbcParam::ERRORSALLOWED]->setup(
    "error!sAllowed", "Whether to allow import errors",
    "The default is not to use any model which had errors when reading the "
    "mps file.  Setting this to 'on' will allow all errors from which the "
    "code can recover simply by ignoring the error.  There are some errors "
    "from which the code can not recover, e.g., no ENDATA.  This has to be "
    "set before import, i.e., -errorsAllowed on -import xxxxxx.mps.");

  parameters_[CbcParam::MESSAGES]->setup(
    "mess!ages", "Controls whether standardised message prefix is printed",
    "By default, messages have a standard prefix, such as:\n   Cbc0005 2261  "
    "Objective 109.024 Primal infeas 944413 (758)\nbut this program turns "
    "this off to make it look more friendly.  It can be useful to turn them "
    "back on if you want to be able to 'grep' for particular messages or if "
    "you intend to override the behavior of a particular message.");

  parameters_[CbcParam::PREPROCNAMES]->setup(
    "PrepN!ames", "If column names will be kept in pre-processed model",
    "Normally the preprocessed model has column names replaced by new names "
    "C0000... Setting this option to on keeps original names in variables "
    "which still exist in the preprocessed problem");

  parameters_[CbcParam::PREPROCTIMES]->setup(
    "preprocT!imes", "Whether to report where preprocessing spent its time",
    "When on, preprocessing ends with a table of wall-clock time per phase "
    "(presolve, LP solves, probing, ...) and one row per preprocessing pass, "
    "and postprocessing reports its own breakdown.  Times include every "
    "preprocessing attempt, e.g. the simpler retry after a failed first one.");

  parameters_[CbcParam::SOS]->setup(
    "sos!Options", "Whether to use SOS from AMPL",
    "Normally if AMPL says there are SOS variables they should be used, but "
    "sometimes they should be turned off - this does so.");

  parameters_[CbcParam::SINGLETONBOUNDS]->setup(
    "singleton!Bounds",
    "Whether to tighten variable bounds from singleton rows before solve",
    "When on, singleton rows (rows with a single nonzero) are used to "
    "tighten variable bounds before the initial LP solve and conflict "
    "graph construction. This is a cheap preprocessing step that can "
    "fix variables and reduce the problem size.");

  parameters_[CbcParam::CUTFILTERALWAYS]->setup(
    "cutFilterA!lways",
    "Whether to filter new cuts regardless of problem and round size",
    "When on, the cut parallelism filter ignores cutFilterMinCols, "
    "cutFilterMinElements and cutFilterMinCandidates and filters every "
    "round.",
    CoinParam::displayPriorityLow);

  parameters_[CbcParam::CLIQUEFILTERALWAYS]->setup(
    "cliqueFilterA!lways",
    "Whether to filter clique cuts regardless of problem and cut count",
    "When on, the clique, odd-wheel and implied-clique cut generators "
    "ignore cliqueFilterMinCols and cliqueFilterMinCandidates and always "
    "filter their cuts.",
    CoinParam::displayPriorityLow);

  parameters_[CbcParam::IMPLIEDCLIQUEFILTER]->setup(
    "impliedCliqueF!ilter",
    "Whether the implied-clique cut generator filters its cuts",
    "The implied-clique cut generator normally only removes duplicate "
    "cuts, since the per-column filter used for clique cuts was measured "
    "to remove almost nothing here. When on, it applies that filter too. "
    "cliqueFilterAlways also turns it on.",
    CoinParam::displayPriorityLow);

  parameters_[CbcParam::AUTOTUNECUTS]->setup(
    "auto!TuneCuts",
    "Whether to auto-tune cut generators based on problem class",
    "When on, CBC analyzes instance features to classify the problem "
    "(pure set partitioning, set packing, set covering, mixed SPP, etc.) "
    "and tailors cut generator selection, effort, and filtering automatically, "
    "disabling ineffective generators that waste time. Only parameters still "
    "at 'auto' (the default of the individual cut generators, e.g. gomoryCuts, "
    "cliqueCuts, zeroHalfCuts, ...) are changed; anything set explicitly, "
    "including 'gomoryCuts ifmove', is never touched. The class found and each "
    "parameter changed are logged. See problemClass to force a class, and "
    "cutPassRatio/minDropRatio to scale effort relative to the resolved values.");

  parameters_[CbcParam::SPPGRASPROOTKEEPORIGINAL]->setup(
    "sppGraspRootKeepOriginal",
    "Keep the original-model SppGrasp call before an experimental root sequence",
    "Experimental. When on, retain the pre-preprocessing SppGrasp call even "
    "when sppGraspRootSequence requests an explicit root order. The ordered "
    "root calls still run afterward. Default off preserves the existing "
    "experimental sequence behavior.");

  parameters_[CbcParam::PREROOTLPSTRENGTHENING]->setup(
    "preRootLPStr!enghtening",
    "Whether to run the pre-root-LP strengthening phase before -solve",
    "When on (the default), -solve/BAB runs bound propagation, clique "
    "strengthening, coefficient strengthening, optional knapsack covers, and "
    "row reductions, in that order, ahead of the root LP relaxation. Individual "
    "steps can be controlled through their parameters. Turning this off "
    "skips the whole phase for -solve.");

  parameters_[CbcParam::COEFSTRENGTHENING]->setup(
    "coefStr!engthening",
    "Whether to tighten oversized integer coefficients before the root LP",
    "When on (the default), the pre-root-LP strengthening "
    "phase shrinks integer coefficients that are larger than their row's "
    "slack, adjusting the right-hand side to compensate. This is the "
    "classic \"big-M\" strengthening: the LP relaxation gets tighter while "
    "the integer-feasible set is unchanged. It needs no LP information and "
    "removes no variable, so it runs before the first relaxation is solved "
    "and leaves the model callbacks see intact. Requires "
    "-preRootLPStrenghtening to be on for -solve. LP-only commands run "
    "this phase only when -rowReductions force is set.");

  parameters_[CbcParam::PREROOTKNAPSACKCUTS]->setup(
    "preRootKnapsackCuts",
    "Generate lifted knapsack covers before the first root LP",
    "Off by default. Generate LP-independent lifted "
    "covers from one-sided binary knapsack rows after coefficient "
    "strengthening. The cuts preserve the integer-feasible set and are "
    "added before the initial MIP relaxation. The deterministic work-limited "
    "pass can run past the overall time limit once started. Requires "
    "-preRootLPStrenghtening on. LP-only actions do not add these cuts "
    "unless -rowReductions force is also set.");

  parameters_[CbcParam::ROWREDUCTIONS]->setup(
    "rowRed!uctions",
    "Whether to remove redundant rows before the root LP",
    "When on (the default), the pre-root-LP strengthening phase removes "
    "rows that cannot constrain the problem: rows all of whose columns are "
    "fixed, and rows that are duplicates or scalar multiples of another row "
    "(the survivor inherits the intersection of the two rows' bounds). "
    "Candidates are found with a scale-invariant row hash, so the cost is "
    "one pass over the nonzeros plus one sort of the rows, and every "
    "candidate pair is verified coefficient by coefficient before anything "
    "is deleted. The smaller model is then seen by the root LP and "
    "subsequent cut rounds. "
    "Unlike the phase's other steps this one applies to MIPs only: it "
    "deletes rows, a deleted row has no dual value, and there is no "
    "postsolve at this point to recover one. Cbc reports no duals for a "
    "MIP, so this is free on the branch-and-bound path, but it is skipped "
    "for the LP-only commands (-solveContinuous, -dualSimplex, "
    "-primalSimplex, -barrier) unless this parameter is set to force. "
    "force: like on, but also removes rows on the LP-only commands, so "
    "that e.g. -initialSolve solves exactly the LP the branch-and-bound "
    "root sees (useful for benchmarking root LP methods); dual values "
    "are then not available for removed rows. Requires "
    "-preRootLPStrenghtening to be on for -solve.");
  parameters_[CbcParam::ROWREDUCTIONS]->appendKwd("force", ROWREDUCTIONS_FORCE);

  parameters_[CbcParam::USESOLUTION]->setup(
    "force!Solution", "Whether to use given solution as crash for BAB",
    "If on then tries to branch to solution given by AMPL or priorities "
    "file.");
}

// ###########################################################################
// ###########################################################################

void CbcParameters::addCbcSolverCutParams()
{
  for (int code = CbcParam::FIRSTCUTPARAM + 1;
    code < CbcParam::LASTCUTPARAM; code++) {
    getParam(code)->setType(CoinParam::paramKwd);
    getParam(code)->setPushFunc(CbcParamUtils::pushCbcSolverKwdParam);
  }

  parameters_[CbcParam::CLIQUECUTS]->setup(
    "clique!Cuts", "Whether to use clique cuts",
    "This switches on clique cuts (either at root or in entire tree). "
    "An improved version of the Bron-Kerbosch algorithm is used to separate cliques.");

  parameters_[CbcParam::CUTSTRATEGY]->setup(
    "cuts!OnOff", "Switches all cuts on or off",
    "This can be used to switch on or off all cuts (apart from Reduce and "
    "Split).  Then you can set individual ones off or on.  See branchAndCut "
    "for information on options.");

  parameters_[CbcParam::FLOWCUTS]->setup(
    "flow!CoverCuts", "Whether to use Flow Cover cuts",
    CUTS_LONGHELP
    " Reference: https://github.com/coin-or/Cgl/wiki/CglFlowCover");

  parameters_[CbcParam::GMICUTS]->setup(
    "GMI!Cuts", "Whether to use alternative Gomory cuts",
    CUTS_LONGHELP " This version is by Giacomo Nannicini and may be more "
                  "robust than gomoryCuts.");

  parameters_[CbcParam::GOMORYCUTS]->setup(
    "gomory!Cuts", "Whether to use Gomory cuts",
    "The original cuts - beware of imitations!  Having gone out of favor, "
    "they are now more fashionable as LP solvers are more robust and they "
    "interact well with other cuts.  They will almost always give cuts "
    "(although in this executable they are limited as to number of variables "
    "in cut).  However the cuts may be dense so it is worth experimenting "
    "(Long allows any length). " CUTS_LONGHELP
    " Reference: https://github.com/coin-or/Cgl/wiki/CglGomory");

  parameters_[CbcParam::IMPLIEDCLIQUECUTS]->setup(
    "implied!CliqueCuts", "Whether to use implied-clique cuts",
    "Strengthens rows shaped like x1 + x2 + ... + xk <= M*y (all binary; "
    "typically modelling 'x1 OR x2 OR ... -> y') by rooting a clique "
    "search at the complement of every binary variable y in the conflict "
    "graph and greedily growing it with conflicting literals (including "
    "complemented ones, e.g. (1-xj) <= y), producing a disaggregated cut "
    "that dominates the original row. Distinct from cliqueCuts (CglBKClique): "
    "that runs a general Bron-Kerbosch search over the whole fractional-"
    "vertex induced subgraph, while this generator does one cheap "
    "hub-rooted greedy extension per binary variable using the same "
    "conflict graph, no row parsing required. Benchmarking found most of "
    "the same cliques are eventually rediscovered by cliqueCuts given "
    "enough rounds, but a few instances show a large, durable bound "
    "improvement that cliqueCuts does not reach, and several more reach "
    "the same final bound strictly sooner when both run together -- "
    "useful since CBC's cut loop and node budget both reward faster "
    "bound convergence. Requires the conflict graph (see cgraph).");

  parameters_[CbcParam::KNAPSACKCUTS]->setup(
    "knapsack!Cuts", "Whether to use Knapsack cuts",
    CUTS_LONGHELP
    " Reference: https://github.com/coin-or/Cgl/wiki/CglKnapsackCover");

  parameters_[CbcParam::KNAPSACKCONFLICT]->setup(
    "knapsackConf!lict", "Conflict-aware knapsack cover separation",
    "Groups knapsack items whose literals (variables or complements) form a "
    "clique of the conflict graph into one virtual item, with the weight of "
    "its lightest item, and separates lifted covers of the aggregated "
    "knapsack (cover by disjoint cliques cuts). post: groups seeded by a "
    "greedy cover; pre: groups formed by decreasing LP value, with "
    "knapsackConflictTol as maximum relative weight spread and then with "
    "the looser spreads 0.5, 2 and any; both: post and pre. Requires the "
    "conflict graph (see cgraph).",
    CoinParam::displayPriorityLow);
  parameters_[CbcParam::KNAPSACKCONFLICT]->appendKwd("off", 0);
  parameters_[CbcParam::KNAPSACKCONFLICT]->appendKwd("post", 1);
  parameters_[CbcParam::KNAPSACKCONFLICT]->appendKwd("pre", 2);
  parameters_[CbcParam::KNAPSACKCONFLICT]->appendKwd("both", 3);
  parameters_[CbcParam::KNAPSACKCONFLICT]->setDefault("off");

  parameters_[CbcParam::KNAPSACKCONFLICTTOL]->setup(
    "knapsackConflictTol", "Weight tolerance for conflict-aware knapsack groups",
    0.0, 1.0e10,
    "Maximum relative weight spread (max/min - 1) of a group formed by "
    "knapsackConflict pre. 0 groups only equal weights.",
    CoinParam::displayPriorityLow);

  parameters_[CbcParam::KNAPSACKCONFLICTMINROOTGAIN]->setup(
    "knapsackConflictMinRootGain", "Minimum root bound gain for tree conflict separation",
    0.0, 1.0e10,
    "If positive and the total root-cut bound improvement divided by "
    "max(1, abs(initial root bound)) is smaller than this value, disable "
    "conflict-aware knapsack separation in the tree. Ordinary knapsack "
    "cuts are unaffected. 0 disables this safeguard.",
    CoinParam::displayPriorityLow);

  parameters_[CbcParam::LAGOMORYCUTS]->setup(
    "lagomory!Cuts", "Whether to use Lagrangean Gomory cuts",
    "This is a gross simplification of 'A Relax-and-Cut Framework for "
    "Gomory's Mixed-Integer Cuts' by Matteo Fischetti & Domenico Salvagnin.  "
    "This simplification just uses original constraints while modifying "
    "objective using other cuts. So you don't use messy constraints "
    "generated by Gomory etc. A variant is to allow non messy cuts e.g. "
    "clique cuts. So 'only' does this while 'clean' also allows integral "
    "valued cuts.  'End' is recommended and waits until other cuts have "
    "finished before it does a few passes. The length options for gomory "
    "cuts are used.");

  parameters_[CbcParam::LANDPCUTS]->setup(
    "lift!AndProjectCuts", "Whether to use lift-and-project cuts",
    "These cuts may be expensive to compute. " CUTS_LONGHELP
    " Reference: https://github.com/coin-or/Cgl/wiki/CglLandP");

  parameters_[CbcParam::LATWOMIRCUTS]->setup(
    "latwomir!Cuts", "Whether to use Lagrangean Twomir cuts",
    "This is a Lagrangean relaxation for Twomir cuts.  See lagomoryCuts for "
    "description of options.");

  parameters_[CbcParam::MIRCUTS]->setup(
    "mixed!IntegerRoundingCuts", "Whether to use Mixed Integer Rounding cuts",
    CUTS_LONGHELP
    " Reference: https://github.com/coin-or/Cgl/wiki/CglMixedIntegerRounding2");

  parameters_[CbcParam::ODDWHEELCUTS]->setup(
    "oddwheel!Cuts", "Whether to use odd wheel cuts",
    "This switches on odd-wheel inequalities (either at root or in entire "
    "tree).");

  parameters_[CbcParam::PROBINGCUTS]->setup(
    "probing!Cuts", "Whether to use Probing cuts",
    "Value 'forceOnBut' turns on probing and forces CBC to do probing at every node, but "
    "does only probing, not strengthening etc. Value 'strong' forces CBC to strongly do "
    "probing at every node, that is, also when CBC would usually turn it off because it "
    "hasn't found something. Value 'forceonbutstrong' is like 'forceonstrong', but does "
    "only probing (column fixing) and turns off row strengthening, so the matrix will "
    "not change inside the branch and bound."
    "Reference: https://github.com/coin-or/Cgl/wiki/CglProbing");

  parameters_[CbcParam::REDSPLITCUTS]->setup(
    "reduce!AndSplitCuts", "Whether to use Reduce-and-Split cuts",
    "These cuts may be expensive to generate. " CUTS_LONGHELP
    " Reference: https://github.com/coin-or/Cgl/wiki/CglRedSplit");

  parameters_[CbcParam::REDSPLIT2CUTS]->setup(
    "reduce2!AndSplitCuts", "Whether to use Reduce-and-Split cuts - style 2",
    "This switches on reduce and split cuts (either at root or in entire "
    "tree). This version is by Giacomo Nannicini based on Francois Margot's version. "
    "Standard setting only uses rows in tableau <= 256, long uses all. "
    "These cuts may be expensive to generate. "
    "See option cuts for more information on the possible values.");

  parameters_[CbcParam::RESIDCAPCUTS]->setup(
    "residual!CapacityCuts", "Whether to use Residual Capacity cuts",
    CUTS_LONGHELP
    " Reference: https://github.com/coin-or/Cgl/wiki/CglResidualCapacity");

  parameters_[CbcParam::TWOMIRCUTS]->setup(
    "two!MirCuts", "Whether to use Two phase Mixed Integer Rounding cuts",
    CUTS_LONGHELP
    " Reference: https://github.com/coin-or/Cgl/wiki/CglTwomir");

  parameters_[CbcParam::ZEROHALFCUTS]->setup(
    "zero!HalfCuts", "Whether to use zero half cuts",
    CUTS_LONGHELP " This implementation was written by Alberto Caprara.");

  // Populate the keyword lists
  for (int code = CbcParam::FIRSTCUTPARAM + 1;
    code < CbcParam::LASTCUTPARAM; code++) {
    // First the common keywords
    switch (code) {
    case CbcParam::CUTSTRATEGY:
    case CbcParam::CLIQUECUTS:
    case CbcParam::FLOWCUTS:
    case CbcParam::GMICUTS:
    case CbcParam::GOMORYCUTS:
    case CbcParam::IMPLIEDCLIQUECUTS:
    case CbcParam::KNAPSACKCUTS:
    case CbcParam::LANDPCUTS:
    case CbcParam::MIRCUTS:
    case CbcParam::ODDWHEELCUTS:
    case CbcParam::PROBINGCUTS:
    case CbcParam::REDSPLITCUTS:
    case CbcParam::RESIDCAPCUTS:
    case CbcParam::TWOMIRCUTS:
    case CbcParam::ZEROHALFCUTS:
      parameters_[code]->appendKwd("off", CbcParameters::CGOff);
      parameters_[code]->appendKwd("on", CbcParameters::CGOn);
      parameters_[code]->appendKwd("root", CbcParameters::CGRoot);
      parameters_[code]->appendKwd("ifmove", CbcParameters::CGIfMove);
      parameters_[code]->appendKwd("forceon", CbcParameters::CGForceOn);
      break;
    default:
      break;
    }

    // Now, add some additional keywords for different classes
    switch (code) {
    case CbcParam::GOMORYCUTS:
      parameters_[code]->appendKwd("onglobal", CbcParameters::CGOnGlobal);
      parameters_[code]->appendKwd("forceandglobal", CbcParameters::CGForceAndGlobal);
      parameters_[code]->appendKwd("forcelongon", CbcParameters::CGForceLongOn);
      parameters_[code]->appendKwd("longer", CbcParameters::CGLonger);
      parameters_[code]->appendKwd("shorter", CbcParameters::CGShorter);
      break;
    case CbcParam::GMICUTS:
      parameters_[code]->appendKwd("endonly", CbcParameters::CGEndOnly);
      parameters_[code]->appendKwd("long", CbcParameters::CGLong);
      parameters_[code]->appendKwd("longroot", CbcParameters::CGLongRoot);
      parameters_[code]->appendKwd("longifmove", CbcParameters::CGLongIfMove);
      parameters_[code]->appendKwd("forcelongon", CbcParameters::CGForceLongOn);
      parameters_[code]->appendKwd("longendonly", CbcParameters::CGLongEndOnly);
      break;
    case CbcParam::KNAPSACKCUTS:
      parameters_[code]->appendKwd("onglobal", CbcParameters::CGOnGlobal);
      parameters_[code]->appendKwd("forceandglobal", CbcParameters::CGForceAndGlobal);
      break;
    case CbcParam::LAGOMORYCUTS:
      parameters_[code]->appendKwd("root", CbcParameters::CGRoot);
      parameters_[code]->appendKwd("onlyaswellroot", CbcParameters::CGOnlyAsWellRoot);
      parameters_[code]->appendKwd("cleanaswellroot", CbcParameters::CGCleanAsWellRoot);
      // CGBothAsWellRoot, not CGCleanBothAsWellRoot. This keyword was the only
      // reference to CGCleanBothAsWellRoot anywhere, and CGBothAsWellRoot was
      // referenced only by laTranslate in CbcSolverCutSetup.cpp:82 -- i.e. the
      // two halves of one mode, each unreachable from the other side. The
      // consequence was that "-lagomory bothaswellroot" registered NO Lagrangean
      // generator at all: laTranslate is a std::map, so the missing key made
      // operator[] insert and return 0, and CbcSolverCutSetup.cpp:191-192 then
      // computed laGomory = -1, type = (-1 % 3) + 1 = 0, so neither the
      // (type & 1) GomoryL1 arm nor the (type & 2) GomoryL2 arm fired.
      //
      // Silent rather than diagnosable, and measurably so: on 50v-10 the mode
      // registered exactly one Gomory generator, plain "Gomory", at its normal
      // every-node frequency -- indistinguishable from "-lagomory off". Plain
      // Gomory is added at CbcSolverCutSetup.cpp:196, *before* the
      // "if (!when) gType = -99" at :211, so the -1 did not demote it either;
      // it read as an ordinary Gomory run with a keyword that did nothing.
      //
      // 15 is the right value on the file's own pattern -- onlyaswell 7 /
      // onlyaswellroot 13, cleanaswell 8 / cleanaswellroot 14, bothaswell 9 /
      // bothaswellroot 15 -- and yields type 3 (both L1 and L2) with when 4,
      // i.e. gomoryTypeMajor 20 and root-only, exactly parallel to bothaswell.
      //
      // Deliberately NOT deleting the now-unused CGCleanBothAsWellRoot
      // enumerator: it sits mid-enum, so removing it would renumber
      // CGOnlyInstead, CGCleanInstead, CGBothInstead, CGOnGlobal, CGLonger,
      // CGShorter, CGStrongRoot and CGIfLongOn, all of which are live.
      parameters_[code]->appendKwd("bothaswellroot", CbcParameters::CGBothAsWellRoot);
      // Here, we intentionally drop through to the next set
    case CbcParam::LATWOMIRCUTS:
      parameters_[code]->appendKwd("off", CbcParameters::CGOff);
      parameters_[code]->appendKwd("endonlyroot", CbcParameters::CGEndOnlyRoot);
      parameters_[code]->appendKwd("endcleanroot", CbcParameters::CGEndCleanRoot);
      parameters_[code]->appendKwd("endonly", CbcParameters::CGEndOnly);
      parameters_[code]->appendKwd("endclean", CbcParameters::CGEndClean);
      parameters_[code]->appendKwd("endboth", CbcParameters::CGEndBoth);
      parameters_[code]->appendKwd("onlyaswell", CbcParameters::CGOnlyAsWell);
      parameters_[code]->appendKwd("cleanaswell", CbcParameters::CGCleanAsWell);
      parameters_[code]->appendKwd("bothaswell", CbcParameters::CGBothAsWell);
      parameters_[code]->appendKwd("onlyinstead", CbcParameters::CGOnlyInstead);
      parameters_[code]->appendKwd("cleaninstead", CbcParameters::CGCleanInstead);
      parameters_[code]->appendKwd("bothinstead", CbcParameters::CGBothInstead);
      break;
    case CbcParam::CLIQUECUTS:
    case CbcParam::FLOWCUTS:
    case CbcParam::IMPLIEDCLIQUECUTS:
    case CbcParam::MIRCUTS:
    case CbcParam::ODDWHEELCUTS:
    case CbcParam::ZEROHALFCUTS:
      parameters_[code]->appendKwd("onglobal", CbcParameters::CGOnGlobal);
      break;
    case CbcParam::LANDPCUTS:
      parameters_[code]->appendKwd("iflongon", CbcParameters::CGIfLongOn);
      break;
    case CbcParam::PROBINGCUTS:
      parameters_[code]->appendKwd("onglobal", CbcParameters::CGOnGlobal);
      parameters_[code]->appendKwd("forceonglobal", CbcParameters::CGForceOnGlobal);
      parameters_[code]->appendKwd("forceonbut", CbcParameters::CGForceOnBut);
      parameters_[code]->appendKwd("forceonstrong", CbcParameters::CGForceOnStrong);
      parameters_[code]->appendKwd("forceonbutstrong", CbcParameters::CGForceOnButStrong);
      parameters_[code]->appendKwd("strongroot", CbcParameters::CGStrongRoot);
      break;
    case CbcParam::REDSPLIT2CUTS:
      parameters_[code]->appendKwd("off", CbcParameters::CGOff);
      parameters_[code]->appendKwd("on", CbcParameters::CGOn);
      parameters_[code]->appendKwd("root", CbcParameters::CGRoot);
      parameters_[code]->appendKwd("longon", CbcParameters::CGLongOn);
      parameters_[code]->appendKwd("longroot", CbcParameters::CGLongRoot);
      break;
    case CbcParam::TWOMIRCUTS:
      parameters_[code]->appendKwd("onglobal", CbcParameters::CGOnGlobal);
      parameters_[code]->appendKwd("forceandglobal", CbcParameters::CGForceAndGlobal);
      parameters_[code]->appendKwd("forcelongon", CbcParameters::CGForceLongOn);
      break;
    default:
      break;
    }
  }
}

// ###########################################################################
// ###########################################################################

void CbcParameters::addCbcSolverHeurParams()
{
  for (int code = CbcParam::FIRSTHEURPARAM + 1;
    code < CbcParam::LASTHEURPARAM; code++) {
    getParam(code)->setType(CoinParam::paramKwd);
    getParam(code)->setPushFunc(CbcParamUtils::pushCbcSolverKwdParam);
  }

  parameters_[CbcParam::COMBINE]->setup(
    "combine!Solutions", "Whether to use combine solution heuristic",
    "This switches on a heuristic which does branch and cut on the problem "
    "given by just using variables which have appeared in one or more "
    "solutions. It is obviously only tried after two or more solutions." HEURISTICS_LONGHELP);

  parameters_[CbcParam::CROSSOVER]->setup(
    "combine2!Solutions", "Whether to use crossover solution heuristic",
    "This heuristic does branch and cut on the problem given by "
    "fixing variables which have the same value in two or more solutions. "
    "It obviously only tries after two or more solutions. " HEURISTICS_LONGHELP);

  parameters_[CbcParam::DINS]->setup(
    "Dins", "Whether to try Distance Induced Neighborhood Search", HEURISTICS_LONGHELP);

  parameters_[CbcParam::DIVINGC]->setup(
    "DivingC!oefficient", "Whether to try Coefficient diving heuristic",
    "Coefficient diving selects the fractional variable with the fewest "
    "constraint locks in the rounding direction. It rounds toward the "
    "direction with fewer locks (constraints that would be violated), "
    "breaking ties by smallest fractionality. This tends to minimize "
    "constraint violations during the dive. " HEURISTICS_LONGHELP);

  parameters_[CbcParam::DIVINGF]->setup(
    "DivingF!ractional", "Whether to try Fractional diving heuristic",
    "Fractional diving selects the fractional variable closest to an "
    "integer value and rounds it to the nearest integer. This is the "
    "simplest diving strategy: it always fixes the 'easiest' variable "
    "(smallest fractionality), minimizing the perturbation to the LP "
    "relaxation at each step. " HEURISTICS_LONGHELP);

  parameters_[CbcParam::DIVINGG]->setup(
    "DivingG!uided", "Whether to try Guided diving heuristic",
    "Guided diving uses the best known feasible solution (incumbent) to "
    "decide the rounding direction: each fractional variable is rounded "
    "toward its value in the incumbent. Among candidates, it picks the "
    "variable with the smallest fractional distance in that direction. "
    "This explores the neighborhood of the incumbent, looking for "
    "improving solutions nearby. Requires at least one feasible solution. " HEURISTICS_LONGHELP);

  parameters_[CbcParam::DIVINGL]->setup(
    "DivingL!ineSearch", "Whether to try Linesearch diving heuristic",
    "Linesearch diving selects the variable where rounding to integrality "
    "requires the smallest step relative to how far the variable has moved "
    "from the root LP relaxation. It computes a ratio: (fractional gap to "
    "round) / (distance moved from root). A small ratio means the variable "
    "is nearly integer relative to its movement, making it a natural "
    "candidate to fix. The rounding direction follows the direction of "
    "movement from the root LP solution. " HEURISTICS_LONGHELP);

  parameters_[CbcParam::DIVINGP]->setup(
    "DivingP!seudocost", "Whether to try Pseudocost diving heuristic",
    "Pseudocost diving uses estimated costs of rounding (pseudocosts) to "
    "select the variable and direction that maximizes a score balancing "
    "the fractionality and the ratio of pseudocosts. It rounds in the "
    "direction suggested by the root LP movement and pseudocost "
    "comparison, then scores each variable by "
    "fraction * (pCostDown+1)/(pCostUp+1) (or the reverse). This "
    "combines information from the LP relaxation trajectory with "
    "branching history to make informed rounding decisions. " HEURISTICS_LONGHELP);

  parameters_[CbcParam::DIVINGS]->setup(
    "DivingS!ome", "Whether to try Diving heuristics",
    "This switches on a random diving heuristic at various times. One may "
    "prefer to individually turn diving heuristics on or off. " HEURISTICS_LONGHELP);

  parameters_[CbcParam::DIVINGV]->setup(
    "DivingV!ectorLength", "Whether to try Vectorlength diving heuristic",
    "Vector length diving selects the variable that minimizes the ratio "
    "of objective degradation to the number of constraints the variable "
    "appears in (its column length). The rounding direction is chosen to "
    "improve the objective. This favors variables that are 'well-connected' "
    "in the constraint matrix, since fixing a variable appearing in many "
    "constraints propagates more information to the LP. " HEURISTICS_LONGHELP);

  parameters_[CbcParam::DW]->setup(
    "dw!Heuristic", "Whether to try Dantzig Wolfe heuristic",
    "This heuristic is very very compute intensive. It tries to find a "
    "Dantzig Wolfe structure and use that. " HEURISTICS_LONGHELP);

  parameters_[CbcParam::FEASIBILITYJUMP]->setup(
    "feasibilityJump", "Whether to use the Feasibility Jump heuristic",
    "Feasibility Jump is a primal heuristic that searches for integer-feasible "
    "solutions without LP solves. It maintains a weighted score over constraints "
    "and iteratively flips integer variables toward feasibility. "
    "Effective especially early in the search, when no incumbent solution "
    "exists yet -- getting *some* feasible solution as early as possible "
    "matters on its own, since without one no primal bound (and hence no "
    "gap, no objective-based fixing) is available at all. " HEURISTICS_LONGHELP);

  parameters_[CbcParam::KERNELPUMP]->setup(
    "kernelPump", "Whether to use the Kernel Pump heuristic",
    "Feasibility heuristic of Assuncao, Urrutia and Santos: the binary "
    "variables are split into a kernel and buckets using the LP solution, "
    "and Feasibility Pump is run on growing restrictions of the problem "
    "until a solution is found. Off by default. See the other kernelPump* "
    "parameters. " HEURISTICS_LONGHELP);

  parameters_[CbcParam::FPUMP]->setup(
    "feas!ibilityPump", "Whether to try Feasibility Pump",
    "This switches on feasibility pump heuristic at root. This is due to "
    "Fischetti and Lodi and uses a sequence of LPs to try and get an integer "
    "feasible solution.  Some fine tuning is available by "
    "passFeasibilityPump." HEURISTICS_LONGHELP);

  parameters_[CbcParam::GREEDY]->setup(
    "greedy!Heuristic", "Whether to use a greedy heuristic",
    "Switches on a pair of greedy heuristic which will try and obtain a "
    "solution.  It may just fix a percentage of variables and then try a "
    "small branch and cut run." HEURISTICS_LONGHELP);

  parameters_[CbcParam::HEURISTICSTRATEGY]->setup(
    "heur!isticsOnOff", "Switches most heuristics on or off",
    "This can be used to switch on or off all heuristics.  Then you can set "
    "individual ones off or on.  CbcTreeLocal is not included as it "
    "dramatically alters search.");

  parameters_[CbcParam::LOCALTREE]->setup(
    "local!TreeSearch", "Whether to use local tree search",
    "This switches on a local search algorithm when a solution is found.  "
    "This is from Fischetti and Lodi and is not really a heuristic although "
    "it can be used as one. When used from this program it has limited "
    "functionality.");

  parameters_[CbcParam::NAIVE]->setup(
    "naive!Heuristics", "Whether to try some stupid heuristic",
    "This is naive heuristics which, e.g., fix all integers with costs to "
    "zero!. " HEURISTICS_LONGHELP,
    CoinParam::displayPriorityLow);

  parameters_[CbcParam::PIVOTANDFIX]->setup(
    "pivotAndF!ix", "Whether to try Pivot and Fix heuristic", HEURISTICS_LONGHELP);

#if 0
  parameters_[CbcParam::PIVOTANDCOMPLEMENT]->setup(
      "pivotAndC!omplement", "Whether to try Pivot and Complement heuristic",
      HEURISTICS_LONGHELP);
#endif

  parameters_[CbcParam::PROXIMITY]->setup(
    "proximity!Search", "Whether to do proximity search heuristic",
    "This heuristic looks for a solution close to the incumbent solution "
    "(Fischetti and Monaci, 2012). The idea is to define a sub-MIP without "
    "additional constraints but with a modified objective function intended "
    "to attract the search in the proximity of the incumbent. The approach "
    "works well for 0-1 MIPs whose solution landscape is not too irregular "
    "(meaning the there is reasonable probability of finding an improved "
    "solution by flipping a small number of binary variables), in particular "
    "when it is applied to the first heuristic solutions found at the root "
    "node. " HEURISTICS_LONGHELP); // Can also set different maxNode
                                   // cbcSettings by plusnnnn (and are
                                   // 'on'(on==30)).

  parameters_[CbcParam::RANDROUND]->setup(
    "randomi!zedRounding", "Whether to try randomized rounding heuristic",
    HEURISTICS_LONGHELP);

  parameters_[CbcParam::RENS]->setup(
    "Rens", "Whether to try Relaxation Enforced Neighborhood Search",
    HEURISTICS_LONGHELP " Value 'on' just does 50 nodes. 200, 1000, and "
                        "10000 does that many nodes.");

  parameters_[CbcParam::RINS]->setup(
    "Rins", "Whether to try Relaxed Induced Neighborhood Search",
    HEURISTICS_LONGHELP);

  parameters_[CbcParam::ROUNDING]->setup(
    "round!ingHeuristic", "Whether to use Rounding heuristic",
    "This switches on a simple (but effective) rounding heuristic at each "
    "node of tree.");

  parameters_[CbcParam::SPPGRASP]->setup(
    "sppGrasp", "Whether to use the set partitioning slack GRASP heuristic",
    "The default auto mode enables the heuristic subject to its structural "
    "applicability checks, with 500 million counted work units per call and "
    "the feasibility pump retained by default. On is an alias for auto; "
    "off disables it. Explicit sppGraspWork, sppGraspFpump and feasibilityPump "
    "settings override these defaults. "
    "Applies to supported set partitioning/packing structure (binary variables, "
    "0-1 coefficients, rows sum x = 1 or sum x <= 1), using native singleton "
    "slacks or automatic artificial slacks as controlled by sppGraspArtificial. "
    "A greedy construction guided by the LP "
    "solution followed by local search and a large neighbourhood search "
    "around rows left to their slacks builds good solutions in seconds. "
    "It runs on the original model, before preprocessing (which usually "
    "destroys the structure), and its solution is passed on as incumbent. "
    "See also sppGraspTime and sppGraspNoImprove." HEURISTICS_LONGHELP);

  parameters_[CbcParam::VND]->setup(
    "Vnd!VariableNeighborhoodSearch",
    "Whether to try Variable Neighborhood Search", HEURISTICS_LONGHELP);

  // Populate the keyword lists
  for (int code = CbcParam::FIRSTHEURPARAM + 1;
    code < CbcParam::LASTHEURPARAM; code++) {
    // First the common keywords
    switch (code) {
    case CbcParam::DW:
      parameters_[code]->appendKwd("special", CbcParameters::CGLong);
      parameters_[code]->appendKwd("trial", CbcParameters::CGLonger);
    case CbcParam::HEURISTICSTRATEGY:
    case CbcParam::COMBINE:
    case CbcParam::CROSSOVER:
    case CbcParam::DINS:
    case CbcParam::DIVINGC:
    case CbcParam::DIVINGF:
    case CbcParam::DIVINGG:
    case CbcParam::DIVINGL:
    case CbcParam::DIVINGP:
    case CbcParam::DIVINGS:
    case CbcParam::DIVINGV:
    case CbcParam::FEASIBILITYJUMP:
    case CbcParam::FPUMP:
    case CbcParam::GREEDY:
    case CbcParam::KERNELPUMP:
    case CbcParam::NAIVE:
    case CbcParam::PIVOTANDFIX:
    case CbcParam::PIVOTANDCOMPLEMENT:
    case CbcParam::PROXIMITY:
    case CbcParam::RANDROUND:
    case CbcParam::RENS:
    case CbcParam::RINS:
    case CbcParam::ROUNDING:
    case CbcParam::SPPGRASP:
    case CbcParam::VND:
      parameters_[code]->appendKwd("off", CbcParameters::CGOff);
      parameters_[code]->appendKwd("on", CbcParameters::CGOn);
      parameters_[code]->appendKwd("both", CbcParameters::CGRoot);
      parameters_[code]->appendKwd("before", CbcParameters::CGIfMove);
      break;
    default:
      break;
    }
    // Check the unique keywords
    switch (code) {
    case CbcParam::SPPGRASP:
      parameters_[code]->appendKwd("auto", CbcParameters::CGOn);
      break;
    case CbcParam::COMBINE:
      parameters_[code]->appendKwd("onquick", CbcParameters::HeurOnQuick);
      parameters_[code]->appendKwd("bothquick", CbcParameters::HeurBothQuick);
      parameters_[code]->appendKwd("beforequick", CbcParameters::HeurBeforeQuick);
      break;
    case CbcParam::DINS:
      parameters_[code]->appendKwd("often", CbcParameters::HeurOften);
      break;
    case CbcParam::LOCALTREE:
      parameters_[code]->appendKwd("off", CbcParameters::HeurOff);
      parameters_[code]->appendKwd("on", CbcParameters::HeurOn);
      break;
    case CbcParam::PROXIMITY:
      parameters_[code]->appendKwd("10", CbcParameters::HeurTen);
      parameters_[code]->appendKwd("100", CbcParameters::HeurOneHundred);
      parameters_[code]->appendKwd("300", CbcParameters::HeurThreeHundred);
      break;
    case CbcParam::RENS:
      parameters_[code]->appendKwd("200", CbcParameters::HeurTwoHundred);
      parameters_[code]->appendKwd("1000", CbcParameters::HeurOneThousand);
      parameters_[code]->appendKwd("10000", CbcParameters::HeurTenThousand);
      parameters_[code]->appendKwd("dj", CbcParameters::HeurDj);
      parameters_[code]->appendKwd("djbefore", CbcParameters::HeurDjBefore);
      parameters_[code]->appendKwd("usesolution", CbcParameters::HeurUseSolution);
      break;
    case CbcParam::RINS:
      parameters_[code]->appendKwd("often", CbcParameters::HeurOften);
      break;
    case CbcParam::VND:
      parameters_[code]->appendKwd("intree", CbcParameters::HeurInTree);
      break;
    default:
      break;
    }
  }
}

// ###########################################################################
// ###########################################################################

/* Function to set up cbc (CbcModel) parameters.  */

void CbcParameters::addCbcModelParams()
{

  parameters_[CbcParam::ALLOWABLEGAP]->setup(
    "allow!ableGap",
    "Stop when gap between best possible and incumbent is less than this",
    0.0, 1.0e20,
    "If the gap between best solution and best possible solution is less "
    "than this then the search will be terminated. Default is 1.0e-6, "
    "matching HiGHS' mip_abs_gap default. Also see ratioGap.");

  parameters_[CbcParam::CUTOFF]->setup(
    "cuto!ff", "All solutions must be better than this", -1.0e60, 1.0e60,
    "All solutions must be better than this value (in a minimization sense). "
    " This is also set by cbc whenever it obtains a solution and is set to "
    "the value of the objective for the solution minus the cutoff "
    "increment.");

  parameters_[CbcParam::DIRECTION]->setup(
    "direction", "Minimize or maximize",
    "The default is minimize - use 'direction maximize' for "
    "maximization.\nYou can also use the parameters_ 'maximize' or "
    "'minimize'.");
  parameters_[CbcParam::DIRECTION]->setType(CoinParam::paramKwd);
  parameters_[CbcParam::DIRECTION]->appendKwd("min!imize", CbcParameters::OptDirMinimize);
  parameters_[CbcParam::DIRECTION]->appendKwd("max!imize", CbcParameters::OptDirMaximize);
  parameters_[CbcParam::DIRECTION]->appendKwd("zero", CbcParameters::OptDirZero);

  parameters_[CbcParam::INCREMENT]->setup(
    "inc!rement",
    "A new solution must be at least this much better than the incumbent",
    -1.0e20, 1.0e20,
    "Whenever a solution is found the bound on future solutions is set to "
    "the objective of the solution (in a minimization sense) plus the "
    "specified increment.  If this option is not specified, the code will "
    "try and work out an increment.  E.g., if all objective coefficients are "
    "multiples of 0.01 and only integer variables have entries in objective "
    "then the increment can be set to 0.01.  Be careful if you set this "
    "negative!");

  parameters_[CbcParam::INFEASIBILITYWEIGHT]->setup(
    "inf!easibilityWeight",
    "Each integer infeasibility is expected to cost this much", 0.0, 1.0e20,
    "A primitive way of deciding which node to explore next.  Satisfying "
    "each integer infeasibility is expected to cost this much.");

  parameters_[CbcParam::INTEGERTOLERANCE]->setup(
    "integerT!olerance",
    "For an optimal solution, no integer variable may be farther than this "
    "from an integer value",
    1.0e-20, 0.5,
    "When checking a solution for feasibility, if the difference between the "
    "value of a variable and the nearest integer is less than the integer "
    "tolerance, the value is considered to be integral. Beware of setting "
    "this smaller than the primal tolerance.");

  parameters_[CbcParam::MAXIMIZE]->setup(
    "max!imize", "Set optimization direction to maximize",
    "The default is minimize - use 'maximize' for maximization.\n A synonym "
    "for 'direction maximize'.",
    CoinParam::displayPriorityHigh);
  parameters_[CbcParam::MAXIMIZE]->setType(CoinParam::paramAct);

  parameters_[CbcParam::MAXNODES]->setup(
    "maxN!odes", "Maximum number of nodes to evaluate", 0, COIN_INT_MAX,
    "This is a repeatable way to limit search.  Normally using time is "
    "easier but then the results may not be repeatable.");

  parameters_[CbcParam::MAXNODESNOTIMPROVING]->setup(
    "maxNNI!FS",
    "Maximum number of nodes to be processed without improving the incumbent "
    "solution.",
    -1, COIN_INT_MAX,
    "This criterion specifies that when a feasible solution is available, "
    "the search should continue only if better feasible solutions were "
    "produced in the last nodes.");

  parameters_[CbcParam::MAXSECONDSNOTIMPROVING]->setup(
    "secni!fs", "maximum seconds without improving the incumbent solution",
    -1.0, COIN_DBL_MAX,
    "With this stopping criterion, after a feasible solution is found, the "
    "search should continue only if the incumbent solution was updated "
    "recently, the tolerance is specified here.");
  /* below taken out as crashes code!!
  A discussion on why this "
      "criterion can be useful is included here: "
      "https://yetanothermathprogrammingconsultant.blogspot.com/2019/11/"
      "mip-solver-stopping-criteria.html .");
  */

  parameters_[CbcParam::MAXSOLS]->setup(
    "maxSo!lutions", "Maximum number of feasible solutions to get", 1,
    COIN_INT_MAX / 2,
    "You may want to stop after (say) two solutions or an hour. This is "
    "checked every node in tree, so it is possible to get more solutions "
    "from heuristics.");

  parameters_[CbcParam::MINIMIZE]->setup(
    "min!imize", "Set optimization direction to minimize",
    "The default is minimize - use 'maximize' for maximization.\nThis should "
    "only be necessary if you have previously set maximization. A synonym "
    "for 'direction minimize'.");
  parameters_[CbcParam::MINIMIZE]->setType(CoinParam::paramAct);

  parameters_[CbcParam::MIPOPTIONS]->setup(
    "mipO!ptions", "Dubious options for mip", 0, COIN_INT_MAX, "",
    CoinParam::displayPriorityNone);

  parameters_[CbcParam::MOREMIPOPTIONS]->setup(
    "more!MipOptions", "More dubious options for mip", -1, COIN_INT_MAX,
    "", CoinParam::displayPriorityNone);

#if 0
  parameters_[CbcParam::NUMBERMINI]->setup("miniT!ree",
      "Size of fast mini tree", 0, COIN_INT_MAX,
      "The idea is that I can do a small tree fast. This is a first try and will"
      "hopefully become more sophisticated.", CoinParam::displayPriorityNone);
#endif

  parameters_[CbcParam::NUMBERANALYZE]->setup(
    "numberA!nalyze", "Number of analysis iterations", -COIN_INT_MAX,
    COIN_INT_MAX,
    "This says how many iterations to spend at the root node analyzing the "
    "problem.  This is a first try and will hopefully become more "
    "sophisticated.",
    CoinParam::displayPriorityNone);

  parameters_[CbcParam::REVERSE]->setup(
    "reverse", "Reverses sign of objective",
    "Useful for testing if maximization works correctly",
    CoinParam::displayPriorityNone);
  parameters_[CbcParam::REVERSE]->setType(CoinParam::paramAct);

  parameters_[CbcParam::CUTPASS]->setup(
    "passC!uts", "Number of cut passes at root node", -COIN_INT_MAX, COIN_INT_MAX,
    "A positive value n means up to n passes, stopping once a pass "
    "improves the objective by less than minDrop; a negative value -n "
    "means up to n passes, ignoring minDrop. The default, auto, chooses "
    "by problem size: cutPassSmall if the problem has fewer rows than "
    "sizeSmallRows or fewer columns than sizeSmallCols, otherwise "
    "cutPassMedium if it has fewer columns than sizeLargeCols, otherwise "
    "cutPassLarge. The choice is logged.");
  parameters_[CbcParam::CUTPASS]->setAutoAllowed();

  parameters_[CbcParam::GAPRATIO]->setup(
    "ratio!Gap",
    "Stop when the gap between the best possible solution and the incumbent "
    "is less than this fraction of the larger of the two",
    0.0, 1.0e20,
    "If the gap between the best solution and the best possible solution is "
    "less than this fraction of the objective value at the root node then "
    "the search will terminate. Default is 1.0e-4 (0.01%), matching HiGHS' "
    "mip_rel_gap default.  See 'allowableGap' for a way of using "
    "absolute value rather than fraction.");

  parameters_[CbcParam::TIMELIMIT]->setup(
    "sec!onds", "Maximum seconds for branch and cut", -1.0, 1.0e12,
    "After this many seconds the program will act as if maximum nodes had "
    "been reached. You may wish to also set '-check less' which stops "
    "cbc checking time quite as often which reduces system time.");

  parameters_[CbcParam::STRONGBRANCHING]->setup(
    "strong!Branching", "Number of variables to look at in strong branching",
    0, 999999,
    "In order to decide which variable to branch on, the code will choose up "
    "to this number of unsatisfied variables and try mini up and down "
    "branches.  The most effective one is chosen. If a variable is branched "
    "on many times then the previous average up and down costs may be used - "
    "see number before trust.");

  parameters_[CbcParam::NUMBERBEFORE]->setup(
    "trust!Pseudocosts", "Number of branches before we trust pseudocosts", -3,
    COIN_INT_MAX,
    "Using strong branching computes pseudo-costs.  After this many times "
    "for a variable we just trust the pseudo costs and do not do any more "
    "strong branching.");

  for (int code = CbcParam::FIRSTMODELPARAM + 1;
    code < CbcParam::LASTMODELPARAM; code++) {
    if (getParam(code)->type() == CoinParam::paramInt) {
      getParam(code)->setPushFunc(CbcParamUtils::pushCbcModelIntParam);
    } else {
      getParam(code)->setPushFunc(CbcParamUtils::pushCbcModelDblParam);
    }
  }
}

// ###########################################################################
// ###########################################################################

/*
  Access functions for cut generators. These support lazy
  creation --- if mode_ is other than CGOff, an object is created if
  necessary and a pointer is stored in proto_. The pointer is returned as
  a generic CglCutGenerator or CbcHeuristic. The return value of the function
  is the value of mode_.

  Because the model may have changed, the default for heuristics is to delete
  any existing object and create a new one. This can be suppressed if desired.
*/

CbcParameters::CGMode CbcParameters::getClique(CglCutGenerator *&gen)
{
  if (clique_.mode_ != CbcParameters::CGOff && clique_.proto_ == 0) {
    clique_.proto_ = new CglClique();
    clique_.proto_->setStarCliqueReport(clique_.starCliqueReport_);
    clique_.proto_->setRowCliqueReport(clique_.rowCliqueReport_);
    clique_.proto_->setMinViolation(clique_.minViolation_);
  }
  gen = dynamic_cast< CglCutGenerator * >(clique_.proto_);

  return (clique_.mode_);
}

CbcParameters::CGMode CbcParameters::getFlow(CglCutGenerator *&gen)

{
  if (flow_.mode_ != CbcParameters::CGOff && flow_.proto_ == 0) {
    flow_.proto_ = new CglFlowCover();
  }
  gen = dynamic_cast< CglCutGenerator * >(flow_.proto_);

  return (flow_.mode_);
}

CbcParameters::CGMode CbcParameters::getGomory(CglCutGenerator *&gen)
{
  if (gomory_.mode_ != CbcParameters::CGOff && gomory_.proto_ == 0) {
    gomory_.proto_ = new CglGomory();
    gomory_.proto_->setLimitAtRoot(gomory_.limitAtRoot_);
    gomory_.proto_->setLimit(gomory_.limit_);
  }
  gen = dynamic_cast< CglCutGenerator * >(gomory_.proto_);

  return (gomory_.mode_);
}

CbcParameters::CGMode CbcParameters::getKnapsack(CglCutGenerator *&gen)
{
  if (knapsack_.mode_ != CbcParameters::CGOff && knapsack_.proto_ == 0) {
    knapsack_.proto_ = new CglKnapsackCover();
  }
  gen = dynamic_cast< CglCutGenerator * >(knapsack_.proto_);

  return (knapsack_.mode_);
}

CbcParameters::CGMode CbcParameters::getMir(CglCutGenerator *&gen)
{
  if (mir_.mode_ != CbcParameters::CGOff && mir_.proto_ == 0) {
    mir_.proto_ = new CglMixedIntegerRounding2();
  }
  gen = dynamic_cast< CglCutGenerator * >(mir_.proto_);

  return (mir_.mode_);
}

CbcParameters::CGMode CbcParameters::getProbing(CglCutGenerator *&gen)
{
  if (probing_.mode_ != CbcParameters::CGOff && probing_.proto_ == 0) {
    probing_.proto_ = new CglProbing();
    probing_.proto_->setUsingObjective(probing_.usingObjective_);
    probing_.proto_->setMaxPass(probing_.maxPass_);
    probing_.proto_->setMaxPassRoot(probing_.maxPassRoot_);
    probing_.proto_->setMaxProbe(probing_.maxProbe_);
    probing_.proto_->setMaxProbeRoot(probing_.maxProbeRoot_);
    probing_.proto_->setMaxLook(probing_.maxLook_);
    probing_.proto_->setMaxLookRoot(probing_.maxLookRoot_);
    probing_.proto_->setMaxElements(probing_.maxElements_);
    probing_.proto_->setRowCuts(probing_.rowCuts_);
  }
  gen = dynamic_cast< CglCutGenerator * >(probing_.proto_);

  return (probing_.mode_);
}

CbcParameters::CGMode CbcParameters::getRedSplit(CglCutGenerator *&gen)

{
  if (redSplit_.mode_ != CbcParameters::CGOff && redSplit_.proto_ == 0) {
    redSplit_.proto_ = new CglRedSplit();
  }
  gen = dynamic_cast< CglCutGenerator * >(redSplit_.proto_);

  return (redSplit_.mode_);
}

CbcParameters::CGMode CbcParameters::getTwomir(CglCutGenerator *&gen)
{
  if (twomir_.mode_ != CbcParameters::CGOff && twomir_.proto_ == 0) {
    twomir_.proto_ = new CglTwomir();
    twomir_.proto_->setMaxElements(twomir_.maxElements_);
  }
  gen = dynamic_cast< CglCutGenerator * >(twomir_.proto_);

  return (twomir_.mode_);
}

CbcParameters::HeurMode CbcParameters::getFeasPump(CbcHeuristic *&gen,
  bool alwaysCreate)

{
  if (fpump_.mode_ != CbcParameters::HeurOff && (fpump_.proto_ == 0 || alwaysCreate)) {
    if (fpump_.proto_) {
      delete fpump_.proto_;
    }
    fpump_.proto_ = new CbcHeuristicFPump(*model_);
    fpump_.proto_->setMaximumPasses(fpump_.iters_);
  }
  gen = dynamic_cast< CbcHeuristic * >(fpump_.proto_);

  return (fpump_.mode_);
}

/*
  Access functions for heuristics. These support lazy
  creation --- if mode_ is other than HeurOff, an object is created if
  necessary and a pointer is stored in proto_. The pointer is returned as
  a generic CbcHeuristic. The return value of the function
  is the value of mode_.

  Because the model may have changed, the default for heuristics is to delete
  any existing object and create a new one. This can be suppressed if desired.
*/

CbcParameters::HeurMode CbcParameters::getCombine(CbcHeuristic *&gen,
  bool alwaysCreate)

{
  if (combine_.mode_ != CbcParameters::HeurOff && (combine_.proto_ == 0 || alwaysCreate)) {
    if (combine_.proto_) {
      delete combine_.proto_;
    }
    // TODO Should we be passing a pointer here? Otherwise, making a copy
    combine_.proto_ = new CbcHeuristicLocal(*model_);
    combine_.proto_->setSearchType(combine_.trySwap_);
  }
  gen = dynamic_cast< CbcHeuristic * >(combine_.proto_);

  return (combine_.mode_);
}

CbcParameters::HeurMode CbcParameters::getGreedyCover(CbcHeuristic *&gen,
  bool alwaysCreate)

{
  if (greedyCover_.mode_ != CbcParameters::HeurOff && (greedyCover_.proto_ == 0 || alwaysCreate)) {
    if (greedyCover_.proto_) {
      delete greedyCover_.proto_;
    }
    greedyCover_.proto_ = new CbcHeuristicGreedyCover(*model_);
  }
  gen = dynamic_cast< CbcHeuristic * >(greedyCover_.proto_);

  return (greedyCover_.mode_);
}

CbcParameters::HeurMode
CbcParameters::getGreedyEquality(CbcHeuristic *&gen,
  bool alwaysCreate)

{
  if (greedyEquality_.mode_ != CbcParameters::HeurOff && (greedyEquality_.proto_ == 0 || alwaysCreate)) {
    if (greedyEquality_.proto_) {
      delete greedyEquality_.proto_;
    }
    greedyEquality_.proto_ = new CbcHeuristicGreedyEquality(*model_);
  }
  gen = dynamic_cast< CbcHeuristic * >(greedyEquality_.proto_);

  return (greedyEquality_.mode_);
}

CbcParameters::HeurMode CbcParameters::getRounding(CbcHeuristic *&gen,
  bool alwaysCreate)

{
  if (rounding_.mode_ != CbcParameters::HeurOff && (rounding_.proto_ == 0 || alwaysCreate)) {
    if (rounding_.proto_) {
      delete rounding_.proto_;
    }
    rounding_.proto_ = new CbcRounding(*model_);
  }
  gen = dynamic_cast< CbcHeuristic * >(rounding_.proto_);

  return (rounding_.mode_);
}

CbcParameters::HeurMode
CbcParameters::getLocalTree(CbcTreeLocal *&localTree,
  bool alwaysCreate)

{
  if (localTree_.mode_ != CbcParameters::HeurOff && (localTree_.proto_ == 0 || alwaysCreate)) {
    if (localTree_.proto_) {
      delete localTree_.proto_;
    }
    localTree_.proto_ = new CbcTreeLocal(
      model_, localTree_.soln_, localTree_.range_, localTree_.typeCuts_,
      localTree_.maxDiverge_, localTree_.timeLimit_, localTree_.nodeLimit_,
      localTree_.refine_);
  }
  localTree = localTree_.proto_;

  return (localTree_.mode_);
}

/*
  A bunch of little translation helper routines leading up to a version of
  setBaBStatus that figures it all out given a CbcModel and BACWhere code.
  This translation needs to be centralised to avoid sprinkling magic numbers
  all through the code.

  Be a bit careful with the translation routines --- they aren't sensitive to
  where the search stopped.
*/

CbcParameters::BACMajorStatus CbcParameters::translateMajor(int status)

{
  switch (status) {
  case -1: {
    return (CbcParameters::BACNotRun);
  }
  case 0: {
    return (CbcParameters::BACFinish);
  }
  case 1: {
    return (CbcParameters::BACStop);
  }
  case 2: {
    return (CbcParameters::BACAbandon);
  }
  case 5: {
    return (CbcParameters::BACUser);
  }
  default: {
    return (CbcParameters::BACInvalid);
  }
  }
}

CbcParameters::BACMinorStatus CbcParameters::translateMinor(int status)

{
  switch (status) {
  case -1: {
    return (CbcParameters::BACmInvalid);
  }
  case 0: {
    return (CbcParameters::BACmFinish);
  }
  case 1: {
    return (CbcParameters::BACmInfeas);
  }
  case 2: {
    return (CbcParameters::BACmGap);
  }
  case 3: {
    return (CbcParameters::BACmNodeLimit);
  }
  case 4: {
    return (CbcParameters::BACmTimeLimit);
  }
  case 5: {
    return (CbcParameters::BACmUser);
  }
  case 6: {
    return (CbcParameters::BACmSolnLimit);
  }
  case 7: {
    return (CbcParameters::BACmUbnd);
  }
  default: {
    return (CbcParameters::BACmOther);
  }
  }
}

/*
  A bit different --- given an OSI, use its interrogation functions to choose
  an appropriate BACMinorStatus code. Not everything matches up, eh?
*/
CbcParameters::BACMinorStatus
CbcParameters::translateMinor(const OsiSolverInterface *osi)

{
  if (osi->isProvenOptimal()) {
    return (CbcParameters::BACmFinish);
  } else if (osi->isProvenPrimalInfeasible()) {
    return (CbcParameters::BACmInfeas);
  } else if (osi->isProvenDualInfeasible()) {
    return (CbcParameters::BACmUbnd);
  } else {
    return (CbcParameters::BACmOther);
  }
}

/*
  A routine to set the bab_ status block given a CbcModel and an indication
  of where we're at in the search. Really, this is just a big mapping from
  CbcModel codes to CbcGeneric codes.
*/

void CbcParameters::setBaBStatus(CbcParameters::BACWhere where,
  bool haveAnswer,
  OsiSolverInterface *answerSolver)

{
  CbcParameters::BACMajorStatus major;
  CbcParameters::BACMinorStatus minor;

  major = translateMajor(model_->status());

  if (where == CbcParameters::BACwBareRoot || where == CbcParameters::BACwIPPRelax) {
    minor = translateMinor(model_->solver());
  } else {
    minor = translateMinor(model_->secondaryStatus());
  }

  setBaBStatus(major, minor, where, haveAnswer, answerSolver);

  return;
}

/*
  Last, but not least, a routine to print the result.
*/

void CbcParameters::printBaBStatus()

{
  std::cout << "BAC result: stopped ";

  switch (bab_.where_) {
  case CbcParameters::BACwNotStarted: {
    std::cout << "before root relaxation";
    break;
  }
  case CbcParameters::BACwBareRoot: {
    std::cout << "after root relaxation";
    break;
  }
  case CbcParameters::BACwIPP: {
    std::cout << "after integer preprocessing";
    break;
  }
  case CbcParameters::BACwIPPRelax: {
    std::cout << "after solving preprocessed relaxation";
    break;
  }
  case CbcParameters::BACwBAC: {
    std::cout << "after branch-and-cut";
    break;
  }
  default: {
    std::cout << "!!invalid phase code!!";
    break;
  }
  }

  std::cout << std::endl
            << "    Branch-and-cut ";

  switch (bab_.majorStatus_) {
  case CbcParameters::BACNotRun: {
    std::cout << "never got started";
    break;
  }
  case CbcParameters::BACFinish: {
    std::cout << "finished";
    break;
  }
  case CbcParameters::BACStop: {
    std::cout << "stopped on a limit";
    break;
  }
  case CbcParameters::BACAbandon: {
    std::cout << "was abandoned";
    break;
  }
  case CbcParameters::BACUser: {
    std::cout << "stopped due to a user event";
    break;
  }
  default: {
    std::cout << "!!invalid major status code!!";
    break;
  }
  }

  std::cout << "; minor status is ";

  switch (bab_.minorStatus_) {
  case CbcParameters::BACmFinish: {
    std::cout << "optimal";
    break;
  }
  case CbcParameters::BACmInfeas: {
    std::cout << "infeasible";
    break;
  }
  case CbcParameters::BACmUbnd: {
    std::cout << "unbounded";
    break;
  }
  case CbcParameters::BACmGap: {
    std::cout << "reached specified integrality gap.";
    break;
  }
  case CbcParameters::BACmNodeLimit: {
    std::cout << "reached node limit";
    break;
  }
  case CbcParameters::BACmTimeLimit: {
    std::cout << "reached time limit";
    break;
  }
  case CbcParameters::BACmSolnLimit: {
    std::cout << "reached limit on number of solutions";
    break;
  }
  case CbcParameters::BACmUser: {
    std::cout << "stopped due to a user event";
    break;
  }
  case CbcParameters::BACmOther: {
    std::cout << "other";
    break;
  }
  default: {
    std::cout << "!!invalid minor status code!!";
    break;
  }
  }

  std::cout << "." << std::endl;
}

/* vi: softtabstop=2 shiftwidth=2 expandtab tabstop=2
 */
