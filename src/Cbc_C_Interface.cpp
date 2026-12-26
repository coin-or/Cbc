// Copyright (C) 2004, International Business Machines
// Corporation and others.  All Rights Reserved.
// This code is licensed under the terms of the Eclipse Public License (EPL).

#include <cmath>
#include <sstream>
#include <cfloat>
#include <climits>
#include <cctype>
#include <cerrno>
#include <map>
#include <memory>
#include <unordered_map>
#include <string>
#include <vector>
#include <deque>
#include <exception>

#include "Cbc_C_Interface.h"

// Limit OpenBLAS threads whenever OpenBLAS is present, without requiring a
// link-time dependency on it.  On POSIX systems (Linux, macOS) we look up
// the symbol via dlsym(RTLD_DEFAULT) on first call: the helper is a no-op
// when the symbol is absent and fires automatically when OpenBLAS is linked
// directly or transitively — regardless of compiler or -DCLP_USE_OPENBLAS.
// On Windows (MSVC and MinGW) we fall back to the compile-time CLP_USE_OPENBLAS guard.
#if !defined(_WIN32)
#include <dlfcn.h>
namespace {
inline void set_openblas_threads(int n)
{
  typedef void (*fn_t)(int);
  static fn_t fn = reinterpret_cast<fn_t>(dlsym(RTLD_DEFAULT, "openblas_set_num_threads"));
  if (fn)
    fn(n);
}
} // namespace
#elif defined(CLP_USE_OPENBLAS)
extern "C" void openblas_set_num_threads(int num_threads);
inline void set_openblas_threads(int n) { openblas_set_num_threads(n); }
#endif

#ifdef CBC_THREAD
#include <pthread.h>
#endif

#include "CoinPragma.hpp"
//#include "CoinHelperFunctions.hpp"
//#include "CoinPackedMatrix.hpp"
#include "CoinTime.hpp"

#include "CbcModel.hpp"
#include "CbcOutput.hpp"
#include "CbcSolver.hpp"
#include "CbcBranchActual.hpp"

#include "CoinMessageHandler.hpp"
#include "OsiClpSolverInterface.hpp"
#include "OsiFeatures.hpp"
#include "ClpSimplexOther.hpp"
#include "CglCutGenerator.hpp"
#include "CglProbing.hpp"
#include "CglStored.hpp"
#include "CglCliqueStrengthening.hpp"
#include "CglGomory.hpp"
#include "CglGMI.hpp"
#include "CglFlowCover.hpp"
#include "CglZeroHalf.hpp"
#include "CglClique.hpp"
#include "CglBKClique.hpp"
#include "CglOddWheel.hpp"
#include "CglKnapsackCover.hpp"
#include "CglRedSplit.hpp"
#include "CglRedSplit2.hpp"
#include "CglResidualCapacity.hpp"
#include "CglMixedIntegerRounding2.hpp"
#include "CglTwomir.hpp"
#include "CglZeroHalf.hpp"
#include "CglLandP.hpp"
#include "CbcCutGenerator.hpp"
#include "ClpDualRowSteepest.hpp"
#include "ClpDualRowDantzig.hpp"
#include "ClpPEDualRowSteepest.hpp"
#include "ClpPEDualRowDantzig.hpp"
#include "CbcMipStart.hpp"
#include "ClpMessage.hpp"
#include "CoinStaticConflictGraph.hpp"
#include <OsiAuxInfo.hpp>
#include "CoinFileIO.hpp"

class CbcStandaloneProgressAccess {
public:
  static void prepare(CbcModel &model) { model.prepareStandaloneProgress(); }
  static CbcStandaloneProgressHistory history(const CbcModel &model)
  {
    return model.standaloneProgressHistory();
  }
  static void restore(CbcModel &model, const CbcStandaloneProgressHistory &history)
  {
    model.restoreStandaloneProgress(history);
  }
};

static void *xmalloc( const size_t size );
static void *xrealloc( void *ptr, const size_t newSize );
static void Cbc_updateSlack( Cbc_Model *model, const double *ractivity );

#define VALIDATE_ROW_INDEX(iRow, model)  \
      if (iRow<0 || iRow >= Cbc_getNumRows(model)) { \
        fprintf( stderr, "Invalid row index (%d), valid range is [0,%d). At %s:%d\n", \
            iRow, model->solver_->getNumRows()+model->nRows, __FILE__, __LINE__ ); \
        fflush(stderr); \
        abort(); \
      }

#define VALIDATE_COL_INDEX(iColumn , model)  \
  if ( iColumn<0 || iColumn >= Cbc_getNumCols(model) ) { \
    fprintf( stderr, "Invalid column index (%d), valid range is [0,%d). At %s:%d\n", \
        iColumn, model->solver_->getNumCols()+model->nCols, __FILE__, __LINE__ ); \
    fflush(stderr); \
    abort(); \
  }

// returns a pointer to the first position of a std::vector
#define VEC_PTR(vec) (vec->data())

/* to check if solution (and of which type)
 * is available */
enum OptimizationTask {
  ModelNotOptimized      = 0,
  ContinuousOptimization = 1,
  IntegerOptimization    = 2
};


// To allow call backs
class Cbc_MessageHandler
  : public CoinMessageHandler {

public:
  /**@name Overrides */
  //@{
  virtual int print();
  //@}
  /**@name set and get */
  //@{
  /// Model
  const Cbc_Model *model() const;
  void setModel(Cbc_Model *model);
  /// Call back
  void setCallBack(cbc_callback callback);
  //@}

  /**@name Constructors, destructor */
  //@{
  /** Default constructor. */
  Cbc_MessageHandler();
  /// Constructor with pointer to model
  Cbc_MessageHandler(Cbc_Model *model,
    FILE *userPointer = NULL);
  /** Destructor */
  virtual ~Cbc_MessageHandler();
  //@}

  /**@name Copy method */
  //@{
  /** The copy constructor. */
  Cbc_MessageHandler(const Cbc_MessageHandler &);
  /** The copy constructor from an CoinSimplexMessageHandler. */
  Cbc_MessageHandler(const CoinMessageHandler &);

  Cbc_MessageHandler &operator=(const Cbc_MessageHandler &);
  /// Clone
  virtual CoinMessageHandler *clone() const;
  //@}

protected:
  /**@name Data members
       The data members are protected to allow access for derived classes. */
  //@{
  /// Pointer back to model
  Cbc_Model *model_;
  /// call back
  cbc_callback callback_;
  //@}
};

// command line arguments related to the lp relaxation solution
//static char cmdLPoptions[][80] =
//  {"pertv", "idiot", "log", "seconds", "primalt", "dualt", "zerot",
//   "pretol", "psi", "maxit", "crash", "scal" };
//static int nCmcLpOptions = 12;

static char cbc_annouced = 0;



struct Cbc_Model {
  /**
   * Problem is stored here: before optimizing
   * this should be cloned because CBC modifies
   * directly this object dution the solution process
   **/
  OsiClpSolverInterface *solver_;

  std::vector< std::string > vcbcOptions; // to keep the order of the options
  std::map< std::string, std::string > cbcOptions; // to quickly check current value of option

  char relax_;

  // buffer for columns
  int colSpace;
  int nCols;
  int cNameSpace;
  int *cNameStart;
  char *cInt;
  char *cNames;
  double *cLB;
  double *cUB;
  double *cObj;
  int nInt;

  int cElementsSpace;
  CoinBigIndex *cStart;
  int *cIdx;
  double *cCoef;

  std::vector< double > *iniSol;
  double iniObj;

  // buffer for rows
  int rowSpace;
  int nRows;
  int rNameSpace;
  int *rNameStart;
  char *rNames;
  double *rLB;
  double *rUB;
  int rElementsSpace;
  CoinBigIndex *rStart;
  int *rIdx;
  double *rCoef;

  // for fast search of columns
  void *colNameIndex;
  void *rowNameIndex;

  cbc_incumbent_callback inc_callback;
  cbc_progress_info_callback progress_info_callback;
  void *progressInfoData;
  std::unique_ptr< CbcStandaloneProgressHistory > standaloneProgressHistory;
  bool standaloneSppPending = false;
  cbc_callback userCallBack;

  cbc_cut_callback cut_callback;
  std::string cutCBName;
  void *cutCBData;
  int cutCBhowOften;
  char cutCBAtSol;

  enum OptimizationTask lastOptimization;

  /**
   * Incumbent callback callback data
   **/
  void *icAppData;

  /**
   * Progress callback callback data
   **/

#ifdef CBC_THREAD
  pthread_mutex_t cbcMutexCG;
  pthread_mutex_t cbcMutexEvent;
#endif

  double obj_value;

  /* storage of Special Ordered Sets */
  int nSos;
  int sosCap;
  int sosSize;
  int sosElCap;
  int sosElSize;
  int *sosRowStart;
  int *sosType;
  int *sosEl;
  double *sosElWeight;

  /* MIPStart */
  int nColsMS;
  char **colNamesMS;
  double *colValuesMS;
  int charSpaceMS;

  /* space to query conflict graph */
  size_t cg_space;
  size_t *cg_neighs;
  char *cg_iv;

  // parameters
  enum LPMethod lp_method;
  enum ReoptMethod reopt_method;
  int reopt_pert_value;
  int reopt_presolve;
  enum DualPivot dualp;
  enum LPReductions red_type = LPR_Default;

  // lazy constraints
  CglStored *lazyConstrs;

  int int_param[N_INT_PARAMS];
  bool randomSeedSet = false;
  double dbl_param[N_DBL_PARAMS];

  /* used for MIP and continuous, just pointers */
  const double *x;
  const double *rActv;
  const double *rSlk;

  // integer optimization results
  int mipStatus;
  int mipSecStatus;
  char mipIsAbandoned;
  char mipIsProvenOptimal;
  char mipIsProvenInfeasible;
  char mipIsContinuousUnbounded;
  char mipIsNodeLimitReached;
  char mipIsSecondsLimitReached;
  char mipIsSolutionLimitReached;
  char mipIsInitialSolveAbandoned;
  char mipIsInitialSolveProvenOptimal;
  char mipIsInitialSolveProvenPrimalInfeasible;
  double mipBestPossibleObjValue;
  int mipNumSavedSolutions;
  int mipNodeCount;
  std::vector< std::vector< double > > *mipSavedSolution;
  std::vector< double > *mipSavedSolutionObj;
  std::vector< double > *mipBestSolution;
  std::vector< double > *mipRowActivity;

  // to store computed slacks for MIPs and LPs
  std::vector< double > *slack;

  int mipIterationCount;

  // set to 1 after problem summary has been printed (by Cbc_readMps / Cbc_readLp)
  // so Cbc_solve does not print it a second time.
  char problemSummaryPrinted;
};

/* Buffers sizes */
#define INI_COL_SPACE 8192
#define INI_ROW_SPACE 8192

//  bobe including extras.h to get strdup()
#if defined(__MWERKS__)
// #include <extras.h>  // bobe 06-02-14
#endif

#define CbcGetProperty(T, prop) \
  T CBC_LINKAGE      \
    Cbc_##prop(Cbc_Model *m)    \
  {                             \
    return m->model_->prop();   \
  }

#define CbcSetSolverProperty(T, prop)          \
  void CBC_LINKAGE                  \
    Cbc_##prop(Cbc_Model *m, int index, T val) \
  {                                            \
    m->model_->solver()->prop(index, val);     \
  }

//TODO Why is this here?
//const int VERBOSE = 0;

typedef std::unordered_map< std::string, int > NameIndex;

// cut generator to accept callbacks in CBC
//
class CglCallback : public CglCutGenerator
{
    public:
        CglCallback();

        cbc_cut_callback cut_callback_;
        void *appdata;
#ifdef CBC_THREAD
        pthread_mutex_t *cbcMutex;
#endif

        //CbcModel *model;

        /// Copy constructor
        CglCallback(const CglCallback& rhs);

        /// Clone
        virtual CglCutGenerator * clone() const;

        virtual void generateCuts( const OsiSolverInterface & si, OsiCuts & cs,
                const CglTreeInfo info = CglTreeInfo() );

        virtual ~CglCallback();
    private:
};

CglCallback::CglCallback()
    : cut_callback_(NULL),
    appdata(NULL)
#ifdef CBC_THREAD
    ,cbcMutex(NULL)
#endif

{
}

CglCallback::CglCallback(const CglCallback& rhs)
{
    this->cut_callback_ = rhs.cut_callback_;
    this->appdata = rhs.appdata;
#ifdef CBC_THREAD
    this->cbcMutex = rhs.cbcMutex;
#endif
}

CglCutGenerator* CglCallback::clone() const
{
    CglCallback *cglcb = new CglCallback();
    cglcb->cut_callback_ = this->cut_callback_;
    cglcb->appdata = this->appdata;
#ifdef CBC_THREAD
    cglcb->cbcMutex = this->cbcMutex;
#endif

    return static_cast<CglCutGenerator*>(cglcb);
}

void CglCallback::generateCuts( const OsiSolverInterface &si, OsiCuts &cs, const CglTreeInfo info )
{
#ifdef CBC_THREAD
    assert(this->cbcMutex);
    pthread_mutex_lock((this->cbcMutex));
#endif

  this->cut_callback_( (OsiSolverInterface *) &si, &cs, this->appdata, info.level, info.pass );

#ifdef CBC_THREAD
    pthread_mutex_unlock((this->cbcMutex));
#endif
}

CglCallback::~CglCallback()
{

}

class Cbc_EventHandler : public CbcEventHandler {
public:
  virtual CbcAction event(CbcEvent whichEvent);
  Cbc_EventHandler();
  Cbc_EventHandler(CbcModel *model);
  virtual ~Cbc_EventHandler();
  Cbc_EventHandler(const Cbc_EventHandler &rhs);
  Cbc_EventHandler &operator=(const Cbc_EventHandler &rhs);
  virtual CbcEventHandler *clone() const;

  double bestCost;
  double bestBound;
  cbc_incumbent_callback inc_callback;
  cbc_progress_info_callback info_callback;
  void *infoData;
  Cbc_Model *cModel;
  void *appData;
#ifdef CBC_THREAD
  pthread_mutex_t *cbcMutex;
#endif
};

Cbc_EventHandler::Cbc_EventHandler()
  : CbcEventHandler()
  , bestCost(COIN_DBL_MAX)
  , bestBound(COIN_DBL_MIN)
  , inc_callback(NULL)
  , info_callback(NULL)
  , infoData(NULL)
  , cModel(NULL)
  , appData(NULL)
#ifdef CBC_THREAD
  , cbcMutex(NULL)
#endif
{
}

Cbc_EventHandler::Cbc_EventHandler(const Cbc_EventHandler &rhs)
  : CbcEventHandler(rhs)
  , bestCost(rhs.bestCost)
  , bestBound(rhs.bestBound)
  , inc_callback(rhs.inc_callback)
  , info_callback(rhs.info_callback)
  , infoData(rhs.infoData)
  , cModel(rhs.cModel)
  , appData(rhs.appData)
#ifdef CBC_THREAD
  , cbcMutex(rhs.cbcMutex)
#endif

{
}

Cbc_EventHandler::Cbc_EventHandler(CbcModel *model)
  : CbcEventHandler(model)
  , bestCost(COIN_DBL_MAX)
  , bestBound(COIN_DBL_MIN)
  , inc_callback(NULL)
  , info_callback(NULL)
  , infoData(NULL)
  , cModel(NULL)
  , appData(NULL)
#ifdef CBC_THREAD
  , cbcMutex(NULL)
#endif

{
}

Cbc_EventHandler::~Cbc_EventHandler()
{
}

Cbc_EventHandler &Cbc_EventHandler::operator=(const Cbc_EventHandler &rhs)
{
  if (this != &rhs) {
    CbcEventHandler::operator=(rhs);
    this->bestCost = rhs.bestCost;
    this->bestBound = rhs.bestBound;
    this->inc_callback = rhs.inc_callback;
    this->info_callback = rhs.info_callback;
    this->infoData = rhs.infoData;
    this->cModel = rhs.cModel;
    this->appData = rhs.appData;
#ifdef CBC_THREAD
    this->cbcMutex = rhs.cbcMutex;
#endif
  }
  return *this;
}

CbcEventHandler *Cbc_EventHandler::clone() const
{
  return new Cbc_EventHandler(*this);
}

CbcEventHandler::CbcAction Cbc_EventHandler::event(CbcEvent whichEvent)
{
  CbcAction action = noAction;
  // if in sub tree carry on
  if ((model_->specialOptions() & 2048) == 0) {
    if ((whichEvent == solution || whichEvent == heuristicSolution)) {

      OsiSolverInterface *origSolver = model_->solver();
      const OsiSolverInterface *pps = model_->postProcessedSolver(1);

      const OsiSolverInterface *solver = pps ? pps : origSolver;

#ifdef CBC_THREAD
    assert(this->cbcMutex);
    pthread_mutex_lock((this->cbcMutex));
#endif
      if (bestCost >= solver->getObjValue() + 1e-10) {
          bestCost = solver->getObjValue();

        if (this->inc_callback != NULL) {
          int charSize = 0;
          const double *x = solver->getColSolution();
          std::vector< std::pair<std::string, double> > sol;
          for (int i = 0; (i < solver->getNumCols()); ++i) {
            if (fabs(x[i]) <= 1e-7)
                continue;
            sol.push_back( std::pair<std::string, double>( solver->getColName(i), x[i] ));
            charSize += (int)solver->getColName(i).size()+1;
          } // checking non zero cols
          size_t nNZ = sol.size();
          char **cnames = new char*[nNZ];
          double *xv = new double[nNZ];
          cnames[0] = new char[charSize];
          for ( int i=1 ; (i<(int)sol.size()) ; ++i )
              cnames[i] = cnames[i-1] + sol[i-1].first.size()+1;
          for ( int i=0 ; (i<(int)sol.size()) ; ++i )
              strcpy( cnames[i], sol[i].first.c_str() );
          for (int i = 0; (i < (int)nNZ); ++i)
            xv[i] = sol[i].second;

          this->inc_callback(model_, bestCost, nNZ, cnames, xv, this->appData);

          delete[] xv;
          delete[] cnames[0];
          delete[] cnames;
        } // incumbent callback
      } // improved cost
#ifdef CBC_THREAD
    assert(this->cbcMutex);
    pthread_mutex_unlock((this->cbcMutex));
#endif
    } // solution found

    if (whichEvent == progress && this->info_callback) {
      const CbcModel *model = this->getModel();
      const CbcProgressInfo &info = model->progressInfo();
      Cbc_ProgressInfo out;
      out.struct_size = (int)sizeof(Cbc_ProgressInfo);
      out.kind = (int)info.kind;
      out.seconds = info.seconds;
      out.has_incumbent = info.primal < 1.0e49;
      out.has_bound = info.dual > -1.0e49;
      out.primal = out.has_incumbent ? info.primal : COIN_DBL_MAX;
      out.dual = out.has_bound ? info.dual : -COIN_DBL_MAX;
      out.gap = 1.0;
      if (out.has_incumbent && out.has_bound) {
        const double den = std::max(fabs(out.primal), fabs(out.dual));
        out.gap = den > 0.0 && out.primal * out.dual > 0.0 ? fabs(out.primal - out.dual) / den : (out.primal == out.dual ? 0.0 : 1.0);
      }
      out.nodes = info.nodes;
      out.source = info.source;
      // same lock as the incumbent callback: user code never runs in two threads at once
#ifdef CBC_THREAD
      assert(this->cbcMutex);
      pthread_mutex_lock((this->cbcMutex));
#endif
      // the model is the C++ one; the C caller expects its own Cbc_Model handle
      if (this->info_callback(this->cModel, &out, this->infoData))
        action = stop;
#ifdef CBC_THREAD
      pthread_mutex_unlock((this->cbcMutex));
#endif
    }
  } // not in subtree

  return action;
}


//-------------------------------------------------------------------
// Default Constructor
//-------------------------------------------------------------------
Cbc_MessageHandler::Cbc_MessageHandler()
  : CoinMessageHandler()
  , model_(NULL)
  , callback_(NULL)
{
}

//-------------------------------------------------------------------
// Copy constructor
//-------------------------------------------------------------------
Cbc_MessageHandler::Cbc_MessageHandler(const Cbc_MessageHandler &rhs)
  : CoinMessageHandler(rhs)
  , model_(rhs.model_)
  , callback_(rhs.callback_)
{
}

Cbc_MessageHandler::Cbc_MessageHandler(const CoinMessageHandler &rhs)
  : CoinMessageHandler(rhs)
  , model_(NULL)
  , callback_(NULL)
{
}

// Constructor with pointer to model
Cbc_MessageHandler::Cbc_MessageHandler(Cbc_Model *model,
  FILE * /*userPointer*/)
  : CoinMessageHandler()
  , model_(model)
  , callback_(NULL)
{
}

//-------------------------------------------------------------------
// Destructor
//-------------------------------------------------------------------
Cbc_MessageHandler::~Cbc_MessageHandler()
{
}

//----------------------------------------------------------------
// Assignment operator
//-------------------------------------------------------------------
Cbc_MessageHandler &
Cbc_MessageHandler::operator=(const Cbc_MessageHandler &rhs)
{
  if (this != &rhs) {
    CoinMessageHandler::operator=(rhs);
    model_ = rhs.model_;
    callback_ = rhs.callback_;
  }
  return *this;
}
//-------------------------------------------------------------------
// Clone
//-------------------------------------------------------------------
CoinMessageHandler *Cbc_MessageHandler::clone() const
{
  return new Cbc_MessageHandler(*this);
}
int Cbc_MessageHandler::print()
{
  if (callback_) {
    int messageNumber = currentMessage().externalNumber();
    if (currentSource() != "Cbc")
      messageNumber += 1000000;
    int i;
    int nDouble = numberDoubleFields();
    assert(nDouble <= 200);
    double vDouble[200];
    for (i = 0; i < nDouble; i++)
      vDouble[i] = doubleValue(i);
    int nInt = numberIntFields();
    assert(nInt <= 200);
    int vInt[200];
    for (i = 0; i < nInt; i++)
      vInt[i] = intValue(i);
    int nString = numberStringFields();
    assert(nString <= 200);
    char *vString[200];
    for (i = 0; i < nString; i++) {
      std::string value = stringValue(i);
      vString[i] = CoinStrdup(value.c_str());
    }
    callback_(model_, messageNumber,
      nDouble, vDouble,
      nInt, vInt,
      nString, vString);
    for (i = 0; i < nString; i++)
      free(vString[i]);
  }
  return CoinMessageHandler::print();
  return 0;
}
const Cbc_Model *
Cbc_MessageHandler::model() const
{
  return model_;
}
void Cbc_MessageHandler::setModel(Cbc_Model *model)
{
  model_ = model;
}
// Call back
void Cbc_MessageHandler::setCallBack(cbc_callback callback)
{
  callback_ = callback;
}

#include <string>
#include <stdio.h>
#include <iostream>

#if defined(__MWERKS__)
#pragma export on
#endif

/**
 *
 *  C Interface Routines
 *
 */

/* Version */
const char *CBC_LINKAGE Cbc_getVersion()
{
  return CBC_VERSION;
}

// Returns `name` unless it is empty, in which case a unique default name is
// generated for row/column `idx` instead -- matching the "R"/"C" + 7-digit
// zero-padded index format OsiSolverInterface::dfltRowColName() itself would
// use for an unnamed row/column ('rc' is 'r' for rows, 'c' for columns).
//
// This matters because OsiNameDiscipline is set to 1 for this solver (see
// Cbc_newModel()), so OsiSolverInterface::setRowName()/setColName() store
// whatever name they are given verbatim -- including an empty string. If
// every unnamed row/column were stored with the SAME empty-string name, any
// name-based lookup (e.g. python-mip's Model.translate()/var_by_name(), used
// by lazy-constraints/cut-generator callbacks, or Cbc_getColNameIndex()/
// Cbc_getRowNameIndex() for C callers that opt into
// Cbc_storeNameIndexes()) would silently resolve all of them to whichever
// row/column was stored/indexed last. Generating a unique name here keeps
// such lookups reliable even when callers (like the MIP cut/lazy-constraint
// callback path) set CbcModel::setKeepNamesPreproc(true), which otherwise
// would keep these (duplicate, empty) stored names instead of falling back
// to auto-generated ones via CbcModel::branchAndBound()'s dropNames().
static std::string Cbc_rowColNameOrDefault(char rc, const char *name, int idx)
{
  if (name && name[0] != '\0')
    return std::string(name);

  char defaultName[16];
  snprintf(defaultName, sizeof(defaultName), "%c%07d", toupper(rc), idx);
  return std::string(defaultName);
}

static void Cbc_flushCols(Cbc_Model *model) {
  if (model->nCols == 0)
    return;

  OsiClpSolverInterface *solver = model->solver_;

  int colsBefore = solver->getNumCols();
  solver->addCols( model->nCols, model->cStart, model->cIdx, model->cCoef, model->cLB, model->cUB, model->cObj );

  if (model->nInt) {
    for ( int i=0 ; i<model->nCols; ++i )
      if (model->cInt[i])
        solver->setInteger( colsBefore+i );
  }

  for ( int i=0 ; i<model->nCols; ++i ) {
    const char *colName = model->cNames+model->cNameStart[i];
    solver->setColName( colsBefore+i, Cbc_rowColNameOrDefault('c', colName, colsBefore+i) );
  }

  model->nCols = 0;
  model->cStart[0] = 0;
  model->nInt = 0;
  model->cNameStart[0] = 0;
}

static void Cbc_flushRows(Cbc_Model *model) {
  if (model->nRows == 0)
    return;

  OsiClpSolverInterface *solver = model->solver_;

  int rowsBefore = solver->getNumRows();
  solver->addRows(model->nRows, model->rStart, model->rIdx, model->rCoef, model->rLB, model->rUB);

  for ( int i=0 ; i<model->nRows; ++i )
  {
    const int rIdx = rowsBefore+i;
    const char *rowName = model->rNames+model->rNameStart[i];
    solver->setRowName(rIdx, Cbc_rowColNameOrDefault('r', rowName, rIdx));
  }

  model->nRows = 0;
  model->rStart[0] = 0;
  model->rNameStart[0] = 0;
}

// flushes buffers of new variables
static void Cbc_flush( Cbc_Model *model)
{
#ifdef DEBUG
  if (model->rStart && model->cStart) {
    assert( model->rStart[model->nRows] == 0 || model->cStart[model->nCols] == 0 );
  }
#endif

  if ( model->rStart && model->rStart[model->nRows] == 0 ) {
    // rows have no reference to columns, so rows can be added first
    Cbc_flushRows(model);
    Cbc_flushCols(model);
  }
  else
  {
    // cols have no reference to columns, so rows can be added first
    Cbc_flushCols(model);
    Cbc_flushRows(model);
  }
}

static void Cbc_checkSpaceColBuffer( Cbc_Model *model, int additionlNameSpace, int additionalNzSpace )
{
  // initialize buffer
  if ( model->colSpace == 0 )
  {
    // initial buffer allocation
    model->colSpace = INI_COL_SPACE;
    int c = model->colSpace;
    model->nCols = 0;
    model->cNameSpace = std::max(INI_COL_SPACE*7, additionlNameSpace*10);

    model->cNameStart = (int *) xmalloc( sizeof(int)*c );
    model->cNameStart[0] = 0;

    model->cInt = (char *) xmalloc( sizeof(char)*c );
    model->cNames = (char *) xmalloc( sizeof(char)*model->cNameSpace );
    model->cLB = (double *) xmalloc( sizeof(double)*c );
    model->cUB = (double *)xmalloc( sizeof(double)*c );
    model->cObj = (double *)xmalloc( sizeof(double)*c );
    model->cStart = (CoinBigIndex *) xmalloc( sizeof(CoinBigIndex)*c );
    model->cStart[0] = 0;

    model->cElementsSpace = std::max(INI_COL_SPACE*5, additionalNzSpace*10);
    model->cIdx = (int *) xmalloc( sizeof(int)*model->cElementsSpace );
    model->cCoef = (double *) xmalloc( sizeof(double)*model->cElementsSpace );
  }
  else
  {
    // already allocated, checking for resizes

    // check buffer space
    if (model->nCols+2 >= model->colSpace)
    {
      model->colSpace *= 2;
      int c = model->colSpace;

      model->cNameStart = (int *) xrealloc( model->cNameStart, sizeof(int)*c );
      model->cInt = (char *) xrealloc( model->cInt, sizeof(char)*c );
      model->cLB = (double *) xrealloc( model->cLB, sizeof(double)*c );
      model->cUB = (double *) xrealloc( model->cUB, sizeof(double)*c );
      model->cObj = (double *) xrealloc( model->cObj, sizeof(double)*c );
      model->cStart = (CoinBigIndex *) xrealloc( model->cStart, sizeof(CoinBigIndex)*c );
    }
    // check string buffer space
    int slen = additionlNameSpace + 1;
    int reqsize = slen + model->cNameStart[model->nCols]+1;
    if (reqsize>model->cNameSpace)
    {
      model->cNameSpace = std::max(model->cNameSpace*2, additionlNameSpace);
      model->cNames = (char *) xrealloc( model->cNames, sizeof(char)*model->cNameSpace );
    }

    if (model->cStart[model->nCols]+additionalNzSpace+1 >= model->cElementsSpace) {
      model->cElementsSpace = std::max(model->cStart[model->nCols]+additionalNzSpace+1, model->cElementsSpace*2);
      model->cIdx = (int *) xrealloc( model->cIdx, sizeof(int)*model->cElementsSpace );
      model->cCoef = (double *) xrealloc( model->cCoef, sizeof(double)*model->cElementsSpace );
    } // space on column non-zeros

  } // additional allocations

}

static void Cbc_addColBuffer( Cbc_Model *model,
    const char *name,
    int rNz, int *rIdx, double *rCoef,
    double lb, double ub, double obj,
    char isInteger )
{
#define MAX_COL_NAME_SIZE 1024
  Cbc_checkSpaceColBuffer( model, MAX_COL_NAME_SIZE, rNz );
  int p = model->nCols;
  model->cInt[p] = isInteger;
  model->cLB[p] = lb;
  model->cUB[p] = ub;
  model->cObj[p] = obj;
  model->nInt += (int)isInteger;

  int ps = model->cNameStart[p];
  strncpy( model->cNames+ps, name, MAX_COL_NAME_SIZE );
  int len = std::min( (int)strlen(name), MAX_COL_NAME_SIZE );

  int stNz = model->cStart[p];

  if (rNz) {
#ifdef DEBUG
    for ( int i=0 ; (i<rNz) ; ++i ) {
      VALIDATE_ROW_INDEX(rIdx[i], model);
    }
#endif
    memcpy( model->cIdx+stNz, rIdx, sizeof(int)*rNz  );
    memcpy( model->cCoef+stNz, rCoef, sizeof(double)*rNz  );
  }

  model->nCols++;
  model->cNameStart[model->nCols] = ps + len + 1;
  model->cStart[model->nCols] = stNz + rNz;
#undef MAX_COL_NAME_SIZE
}

static void Cbc_deleteColBuffer( Cbc_Model *model )
{
  if (model->colSpace == 0)
    return;

  free(model->cNameStart);
  free(model->cInt);
  free(model->cNames);
  free(model->cLB);
  free(model->cUB);
  free(model->cObj);
  free(model->cStart);
  free(model->cIdx);
  free(model->cCoef);

  model->cNameStart = NULL;
  model->cInt = NULL;
  model->cNames = NULL;
  model->cLB = NULL;
  model->cUB = NULL;
  model->cObj = NULL;
  model->cStart = NULL;
  model->cIdx = NULL;
  model->cCoef = NULL;

  model->colSpace = model->cNameSpace = model->cElementsSpace = model->nCols = model->nInt = 0;
}

static void Cbc_checkSpaceRowBuffer(Cbc_Model *model, int nzRow, int rowNameLen)
{
  if (model->rowSpace == 0)
  {
    // allocating buffer
    model->rowSpace = INI_ROW_SPACE;
    model->rStart = (CoinBigIndex *)xmalloc(sizeof(CoinBigIndex)*model->rowSpace);
    model->rStart[0] = 0;
    model->rLB = (double *)xmalloc(sizeof(double)*model->rowSpace);
    model->rUB = (double *)xmalloc(sizeof(double)*model->rowSpace);
    model->rNameStart = (int *)xmalloc(sizeof(int)*model->rowSpace);
    model->rNameStart[0] = 0;

    model->rElementsSpace = std::max(INI_ROW_SPACE*15, nzRow*10);
    model->rIdx = (int *)xmalloc(sizeof(int)*model->rElementsSpace);
    model->rCoef = (double *)xmalloc(sizeof(double)*model->rElementsSpace);

    model->rNameSpace = std::max(INI_ROW_SPACE*10, rowNameLen*10);
    model->rNames = (char *)xmalloc(sizeof(char)*model->rNameSpace);
  }
  else
  {
    // checking if some resize is needed
    if (model->nRows+2 >= model->rowSpace)
    {
      model->rowSpace = std::max(2*model->rowSpace, model->nRows+2);
      model->rStart = (CoinBigIndex *)xrealloc(model->rStart, sizeof(CoinBigIndex)*model->rowSpace);
      model->rLB = (double *)xrealloc(model->rLB, sizeof(double)*model->rowSpace);
      model->rUB = (double *)xrealloc(model->rUB, sizeof(double)*model->rowSpace);
      model->rNameStart = (int *)xrealloc(model->rNameStart, sizeof(int)*model->rowSpace);
    } // rowSpace

    if (model->rStart[model->nRows]+nzRow+1 >= model->rElementsSpace)
    {
      model->rElementsSpace = std::max(2*model->rElementsSpace, model->rStart[model->nRows]+nzRow+1);
      model->rIdx = (int *)xrealloc(model->rIdx, sizeof(int)*model->rElementsSpace);
      model->rCoef = (double *)xrealloc(model->rCoef, sizeof(double)*model->rElementsSpace);
    } // elements space

    if (model->rNameStart[model->nRows]+rowNameLen+2 >= model->rNameSpace)
    {
      model->rNameSpace = std::max(model->rNameSpace*2, model->rNameSpace+rowNameLen+2);
      model->rNames = (char *)xrealloc(model->rNames, sizeof(char)*model->rNameSpace);
    } // row names resize
  } // checks for resize
} // Cbc_checkSpaceRowBuffer

static void Cbc_addRowBuffer(
    Cbc_Model *model,
    int nz,
    const int *rIdx,
    const double *rCoef,
    double rLB,
    double rUB,
    const char *rName)
{
#ifdef DEBUG
  {
    std::vector< char > iv = std::vector<char>( Cbc_getNumCols(model), 0 );
    for ( int i=0 ; i<nz ; ++i ) {
      VALIDATE_COL_INDEX(rIdx[i], model);
      if (iv[rIdx[i]] >= 1) {
        fprintf(stderr, "Error in Cbc_addRow: adding row with repeated column (%d) indexes \n", rIdx[i] );
        exit(1);
      }
      iv[rIdx[i]]++;
    }
  }
#endif
  int nameLen = (int)strlen(rName);
  Cbc_checkSpaceRowBuffer(model, nz, nameLen);
  const int st = model->rStart[model->nRows];

  model->rLB[model->nRows] = rLB;
  model->rUB[model->nRows] = rUB;
  memcpy(model->rIdx + st, rIdx, sizeof(int)*nz);
  memcpy(model->rCoef + st, rCoef, sizeof(double)*nz);

  char *spcName = model->rNames + model->rNameStart[model->nRows];
  strcpy(spcName, rName);

  model->nRows++;
  model->rStart[model->nRows] = st + nz;
  model->rNameStart[model->nRows] = model->rNameStart[model->nRows-1] + nameLen + 1;
}

static void Cbc_deleteRowBuffer(Cbc_Model *model)
{
  if (model->rowSpace == 0)
    return;

  free(model->rStart);
  free(model->rLB);
  free(model->rUB);
  free(model->rNameStart);
  free(model->rIdx);
  free(model->rCoef);
  free(model->rNames);

  model->rStart = NULL;
  model->rLB = NULL;
  model->rUB = NULL;
  model->rNameStart = NULL;
  model->rIdx = NULL;
  model->rCoef = NULL;
  model->rNames = NULL;

  model->rowSpace = 0;
  model->nRows = 0;
  model->rNameSpace = 0;
  model->rElementsSpace = 0;
}

static void Cbc_iniBuffer(Cbc_Model *model)
{
  // initialize columns buffer
  model->colSpace = 0;
  model->nCols = 0;
  model->cNameSpace = 0;
  model->cNameStart = NULL;
  model->cInt = NULL;
  model->cNames= NULL;
  model->cLB = NULL;
  model->cUB = NULL;
  model->cObj = NULL;
  model->cStart = NULL;
  model->cIdx = NULL;
  model->cCoef = NULL;
  model->nInt = 0;
  model->cElementsSpace = 0;

  // initialize rows buffer
  model->rowSpace = 0;
  model->nRows = 0;
  model->rNameSpace = 0;
  model->rNameStart = 0;
  model->rNames = NULL;
  model->rLB = NULL;
  model->rUB = NULL;
  model->rElementsSpace = 0;
  model->rStart = NULL;
  model->rIdx = NULL;
  model->rCoef = NULL;

  // SOS buffer
  model->nSos = 0;
  model->sosCap = 0;
  model->sosSize = 0;
  model->sosElCap = 0;
  model->sosElSize = 0;
  model->sosRowStart = NULL;
  model->sosEl = NULL;
  model->sosElWeight = NULL;
  model->sosType = NULL;

  model->nColsMS = 0;
  model->colNamesMS = NULL;
  model->colValuesMS = NULL;
}

static void Cbc_iniParams( Cbc_Model *model );
static void Cbc_cleanOptResults(Cbc_Model *model);

/* Update CBC (old to new) parameters */
static void synchronizeParams( CbcModel *model, CbcParameters *parameters ) {
  int intValue;

  intValue = model->getIntParam(CbcModel::CbcMaxNumNode);
  parameters->setParamVal(CbcParam::MAXNODES, intValue);

  intValue = model->getIntParam(CbcModel::CbcMaxNodesNotImproving);
  parameters->setParamVal(CbcParam::MAXNODESNOTIMPROVING, intValue);

  intValue = model->getIntParam(CbcModel::CbcMaxNumSol);
  parameters->setParamVal(CbcParam::MAXSOLS, intValue);

  intValue = model->numberStrong();
  parameters->setParamVal(CbcParam::STRONGBRANCHING, intValue);

  intValue = model->numberBeforeTrust();
  parameters->setParamVal(CbcParam::NUMBERBEFORE, intValue);

  intValue = model->numberAnalyzeIterations();
  parameters->setParamVal(CbcParam::NUMBERANALYZE, intValue);

  intValue = model->getMaximumCutPasses();
  parameters->setParamVal(CbcParam::CUTPASSINTREE, intValue);

  intValue = model->getMaximumCutPassesAtRoot();
  parameters->setParamVal(CbcParam::CUTPASS, intValue);

#ifdef CBC_THREAD
  intValue = model->getNumberThreads();
  parameters->setParamVal(CbcParam::THREADS, intValue);
#endif

  intValue = model->getRandomSeed();
  parameters->setParamVal(CbcParam::RANDOMSEED, intValue);

  intValue = model->logLevel();
  parameters->setParamVal(CbcParam::LOGLEVEL, intValue);

  double doubleValue;

  doubleValue = model->getDblParam(CbcModel::CbcInfeasibilityWeight);
  parameters->setParamVal(CbcParam::INFEASIBILITYWEIGHT, doubleValue);

  doubleValue = model->getDblParam(CbcModel::CbcIntegerTolerance);
  parameters->setParamVal(CbcParam::INTEGERTOLERANCE, doubleValue);

  doubleValue = model->getDblParam(CbcModel::CbcCutoffIncrement);
  parameters->setParamVal(CbcParam::INCREMENT, doubleValue);

  doubleValue = model->getDblParam(CbcModel::CbcAllowableGap);
  parameters->setParamVal(CbcParam::ALLOWABLEGAP, doubleValue);

  doubleValue = model->getDblParam(CbcModel::CbcAllowableFractionGap);
  parameters->setParamVal(CbcParam::GAPRATIO, doubleValue);

  doubleValue = model->getCutoff();
  if (fabs(doubleValue)<1.0e40)
    parameters->setParamVal(CbcParam::CUTOFF, doubleValue);

  doubleValue = model->getDblParam(CbcModel::CbcMaximumSeconds);
  parameters->setParamVal(CbcParam::TIMELIMIT, doubleValue);

  doubleValue = model->getDblParam(CbcModel::CbcMaxSecondsNotImproving);
  parameters->setParamVal(CbcParam::MAXSECONDSNOTIMPROVING, doubleValue);
}


/* Default Cbc_Model constructor */
Cbc_Model *CBC_LINKAGE
Cbc_newModel()
{
  Cbc_Model *model = new Cbc_Model();

  Cbc_iniParams(model);

  model->solver_ = new OsiClpSolverInterface();
  model->solver_->messageHandler()->setPrefix(false);
  model->solver_->setIntParam(OsiNameDiscipline, 1);

#if !defined(_WIN32) || defined(CLP_USE_OPENBLAS)
  set_openblas_threads(1);
#endif

  model->relax_ = 0;
  model->obj_value = COIN_DBL_MAX;

  model->inc_callback = NULL;
  model->progress_info_callback = NULL;
  model->progressInfoData = NULL;
  model->userCallBack = NULL;

  model->cut_callback = NULL;
  model->cutCBData = NULL;
  model->cutCBhowOften = -1;
  model->cutCBAtSol = 0;

  model->lastOptimization = ModelNotOptimized;

  model->icAppData = NULL;

  model->colNameIndex = NULL;
  model->rowNameIndex = NULL;

  model->iniSol = NULL;
  model->iniObj = DBL_MAX;

  Cbc_cleanOptResults(model);
  Cbc_iniBuffer(model);

  // MIP Solution storage structures
  model->mipSavedSolution = NULL;
  model->mipSavedSolutionObj = NULL;
  model->mipBestSolution = NULL;
  model->mipRowActivity = NULL;

  model->slack = NULL;

#ifdef CBC_THREAD
  pthread_mutex_init(&(model->cbcMutexCG), NULL);
  pthread_mutex_init(&(model->cbcMutexEvent), NULL);
#endif

  model->lazyConstrs = NULL;

  model->problemSummaryPrinted = 0;

  return model;
}

/* Cbc_Model Destructor */
void CBC_LINKAGE
Cbc_deleteModel(Cbc_Model *model)
{
  Cbc_deleteColBuffer(model);
  Cbc_deleteRowBuffer(model);

  if (model->sosRowStart) {
    free(model->sosRowStart);
    free(model->sosEl);
    free(model->sosElWeight);
    free(model->sosType);
  }

  if (model->cg_space) {
    free( model->cg_iv );
    free( model->cg_neighs );
  }

  if (model->slack) {
    delete model->slack;
  }

#ifdef CBC_THREAD
  pthread_mutex_destroy(&(model->cbcMutexCG));
  pthread_mutex_destroy(&(model->cbcMutexEvent));
#endif

  if (model->colNameIndex)
  {
    NameIndex *m = (NameIndex *)model->colNameIndex;
    delete m;
    m = (NameIndex *)model->rowNameIndex;
    assert( m != NULL );
    delete m;
  }

  if (model->solver_)
    delete model->solver_;

  if (model->iniSol)
    delete model->iniSol;

  if (model->nColsMS) {
    if (model->colNamesMS) {
      free(model->colNamesMS[0]);
      free(model->colNamesMS);
      model->colNamesMS = NULL;
    }
    free(model->colValuesMS);
    model->colValuesMS = NULL;
  }

  if (model->lazyConstrs)
    delete model->lazyConstrs;

  if (model->mipSavedSolution) {
    delete model->mipSavedSolution;
    delete model->mipSavedSolutionObj;
    delete model->mipBestSolution;
    delete model->mipRowActivity;
  }

  delete model;
}

/* Loads a problem (the constraints on the
    rows are given by lower and upper bounds). If a pointer is NULL then the
    following values are the default:
    <ul>
    <li> <code>colub</code>: all columns have upper bound infinity
    <li> <code>collb</code>: all columns have lower bound 0
    <li> <code>rowub</code>: all rows have upper bound infinity
    <li> <code>rowlb</code>: all rows have lower bound -infinity
    <li> <code>obj</code>: all variables have 0 objective coefficient
    </ul>

   Just like the other loadProblem() method except that the matrix is
   given in a standard column major ordered format (without gaps).
*/
void CBC_LINKAGE
Cbc_loadProblem(Cbc_Model *model, const int numcols, const int numrows,
  const CoinBigIndex *start, const int *index,
  const double *value,
  const double *collb, const double *colub,
  const double *obj,
  const double *rowlb, const double *rowub)
{
  OsiClpSolverInterface *solver = model->solver_;

  solver->loadProblem(numcols, numrows, start, index, value,
    collb, colub, obj, rowlb, rowub);
} //  Cbc_loadProblem()

/* should be called after reading a new problem */
static void fillAllNameIndexes(Cbc_Model *model)
{
  if (!model->colNameIndex)
    return;

  OsiClpSolverInterface *solver = model->solver_;
  NameIndex &colNameIndex = *((NameIndex  *)model->colNameIndex);
  colNameIndex.clear();
  NameIndex &rowNameIndex = *((NameIndex  *)model->rowNameIndex);
  rowNameIndex.clear();

  for ( int i=0 ; (i<solver->getNumCols()) ; ++i )
    colNameIndex[solver->getColName(i)] = i;

  for ( int i=0 ; (i<solver->getNumRows()) ; ++i )
    rowNameIndex[solver->getRowName(i)] = i;
}

/** Reads an MPS file
 *
 * @param model problem object
 * @param fileName file name
 * @return returns the number of errors  (see OsiMpsReader class)m
 **/
int CBC_LINKAGE
Cbc_readMps(Cbc_Model *model, const char *filename)
{
  OsiClpSolverInterface *solver = model->solver_;
  // Cbc_writeMps(model, "name") writes name.mps (name.mps.gz with zlib), and
  // the 2.10 reader added ".mps" too. So if "name" itself can't be read and
  // has no extension, read name.mps (or .gz/.bz2) instead.
  std::string fileName(filename ? filename : "");
  {
    std::string asGiven(fileName);
    const size_t slash = fileName.find_last_of("/\\");
    const size_t dot = fileName.find_last_of('.');
    const bool hasExtension = dot != std::string::npos
      && (slash == std::string::npos || dot > slash);
    if (!fileName.empty() && fileName != "-" && fileName != "stdin"
      && !hasExtension && !fileCoinReadable(asGiven)) {
      std::string withExtension = fileName + ".mps";
      if (fileCoinReadable(withExtension))
        fileName = withExtension;
    }
  }
  int status = solver->readMps(fileName.c_str(), true, false);
  if ((status>0)&&(model->int_param[INT_PARAM_LOG_LEVEL] > 0)) {
    fflush(stdout); fflush(stderr);
    fprintf(stderr, "%d errors occurred while reading MPS.\n", status);
    fflush(stderr);
  }

  Cbc_deleteColBuffer(model);
  Cbc_deleteRowBuffer(model);
  Cbc_iniBuffer(model);

  fillAllNameIndexes(model);

  if (status == 0) {
    if (!cbc_annouced) {
      CbcOutput::printSolverHeader(solver->messageHandler(),
        model->int_param[INT_PARAM_LOG_LEVEL]);
      cbc_annouced = 1;
    }
    CbcOutput::printProblemSummary(solver->messageHandler(),
      *solver, model->int_param[INT_PARAM_LOG_LEVEL]);
    model->problemSummaryPrinted = 1;
  }

  return status;
}

// SOS added with Cbc_addSOS are not stored in the solver, so its file
// writers would skip them: temporarily appends them to the solver's sets
// and returns a copy of the original sets, to be restored after writing
static CoinSet *Cbc_appendSOSToSolver(Cbc_Model *model, int *prevNumberSOS)
{
  OsiClpSolverInterface *solver = model->solver_;
  *prevNumberSOS = solver->numberSOS();
  if (model->nSos == 0)
    return NULL;

  CoinSet *prevSets = NULL;
  if (*prevNumberSOS)
    prevSets = new CoinSet[*prevNumberSOS];
  CoinSet *sets = new CoinSet[*prevNumberSOS + model->nSos];
  for ( int i=0 ; i<*prevNumberSOS ; ++i ) {
    prevSets[i] = solver->setInfo()[i];
    sets[i] = solver->setInfo()[i];
  }
  for ( int i=0 ; i<model->nSos ; ++i ) {
    const int start = model->sosRowStart[i];
    sets[*prevNumberSOS+i] = CoinSosSet(model->sosRowStart[i+1]-start,
        model->sosEl+start, model->sosElWeight+start, model->sosType[i]);
  }
  solver->replaceSetInfo(*prevNumberSOS + model->nSos, sets);

  return prevSets;
}

static void Cbc_restoreSolverSOS(Cbc_Model *model, int prevNumberSOS, CoinSet *prevSets)
{
  if (model->nSos == 0)
    return;

  model->solver_->replaceSetInfo(prevNumberSOS, prevSets);
}

/** Writes an MPS file
 *
 * @param model problem object
 * @param fileName file name
 **/
void CBC_LINKAGE
Cbc_writeMps(Cbc_Model *model, const char *filename)
{
  Cbc_flush(model);

  int prevNumberSOS;
  CoinSet *prevSets = Cbc_appendSOSToSolver(model, &prevNumberSOS);
  model->solver_->writeMps(filename, "mps", Cbc_getObjSense(model));
  Cbc_restoreSolverSOS(model, prevNumberSOS, prevSets);
}

int CBC_LINKAGE Cbc_readBasis(Cbc_Model *model, const char *filename) {
  OsiClpSolverInterface *solver = model->solver_;
  ClpSimplex *clps = solver->getModelPtr();
  int status = clps->readBasis(filename);
  if (status == 1) {
    CoinWarmStartBasis *basis = clps->getBasis();
    solver->setWarmStart(basis);
    delete basis;
  }
  return status;
}

int CBC_LINKAGE Cbc_writeBasis(Cbc_Model *model, const char *filename, char writeValues, int formatType) {
  OsiClpSolverInterface *solver = model->solver_;
  ClpSimplex *clps = solver->getModelPtr();
  return clps->writeBasis(filename, writeValues, formatType);
}

/** Writes an LP file
 *
 * @param model problem object
 * @param fileName file name */
void CBC_LINKAGE
Cbc_writeLp(Cbc_Model *model, const char *filename)
{
  Cbc_flush(model);

  char outFile[512];
  strncpy(outFile, filename, 511);

  char *s = NULL;
  if ((s = strstr(outFile, ".lp"))) {
    if (s != outFile) // not at the start
      *s = '\0';
  }

  int prevNumberSOS;
  CoinSet *prevSets = Cbc_appendSOSToSolver(model, &prevNumberSOS);
  model->solver_->writeLp(outFile);
  Cbc_restoreSolverSOS(model, prevNumberSOS, prevSets);
}

/** Reads an LP file
 *
 * @param model problem object
 * @param fileName file name */
int CBC_LINKAGE
Cbc_readLp(Cbc_Model *model, const char *filename)
{
  int result = 1;
  OsiClpSolverInterface *solver = model->solver_;
  result = solver->readLp(filename);
  assert(result == 0);

  Cbc_deleteColBuffer(model);
  Cbc_deleteRowBuffer(model);
  Cbc_iniBuffer(model);

  fillAllNameIndexes(model);

  if (result == 0) {
    if (!cbc_annouced) {
      CbcOutput::printSolverHeader(solver->messageHandler(),
        model->int_param[INT_PARAM_LOG_LEVEL]);
      cbc_annouced = 1;
    }
    CbcOutput::printProblemSummary(solver->messageHandler(),
      *solver, model->int_param[INT_PARAM_LOG_LEVEL]);
    model->problemSummaryPrinted = 1;
  }

  return result;
}

/** Activates the OsiRowCutDebugger with a known reference solution. See
 * Cbc_C_Interface.h for details. */
void CBC_LINKAGE
Cbc_activateRowCutDebugger(Cbc_Model *model, const double *solution,
  char enforceOptimality)
{
  model->solver_->activateRowCutDebugger(solution, enforceOptimality != 0);
}

/** @brief If Cbc was built with gzip compressed files support
  *
  * @return 1 if yes, 0 otherwise
  **/
char CBC_LINKAGE
Cbc_supportsGzip() {
  return (char)CoinFileInput::haveGzipSupport();
}

/** @brief If Cbc was built with bzip2 compressed files support
  *
  * @return 1 if yes, 0 otherwise
  **/
char CBC_LINKAGE
Cbc_supportsBzip2() {
  return (char)CoinFileInput::haveBzip2Support();
}

/* Sets an initial feasible solution
 *
 * @param model problem object
 **/
void CBC_LINKAGE
Cbc_setInitialSolution(Cbc_Model *model, const double *sol)
{
  Cbc_flush(model);
  int n = Cbc_getNumCols(model);
  // We need to manually compute the objective here for some reason
  const double *objvec = Cbc_getObjCoefficients(model);
  double objval = 0;
  for (int i = 0; i < n; i++) {
    objval += objvec[i] * sol[i];
  }

  if (model->iniSol) {
    model->iniSol->resize( Cbc_getNumCols(model) );
    double *iniSol = model->iniSol->data();
    memcpy( iniSol, sol, sizeof(double)*Cbc_getNumCols(model) );
  } else {
    model->iniSol = new std::vector<double>(sol, sol+n);
  }

  model->iniObj = objval;
}


void CBC_LINKAGE
Cbc_setIntParam(Cbc_Model *model, enum IntParam which, const int val) {
  assert(which < N_INT_PARAMS);
  model->int_param[which] = val;
  if (which == INT_PARAM_RANDOM_SEED)
    model->randomSeedSet = true;
}

void CBC_LINKAGE
Cbc_setDblParam(Cbc_Model *model, enum DblParam which, const double val) {
  assert(which < N_DBL_PARAMS);
  model->dbl_param[which] = val;
}

double CBC_LINKAGE
Cbc_getDblParam(Cbc_Model *model, enum DblParam which) {
  assert(which < N_DBL_PARAMS);
  return model->dbl_param[which];
}

int CBC_LINKAGE
Cbc_getIntParam(Cbc_Model *model, enum IntParam which) {
  assert(which < N_INT_PARAMS);
  return model->int_param[which];
}

// The command-line parameter definitions, for matching names and checking
// values the way the command line does without constructing a CbcSolver
static CbcParameters &Cbc_parameterDefinitions()
{
  static CbcParameters definitions;
  return definitions;
}

// Whether name is a command-line action ("solve", "dualSimplex", ...) rather
// than a parameter that takes a value
static bool Cbc_isAction(const std::string &name)
{
  const size_t start = name.find_first_not_of('-');
  if (start == std::string::npos)
    return false;
  const std::string field = name.substr(start);
  CbcParameters &definitions = Cbc_parameterDefinitions();
  for (CoinParamVec *params : { &definitions.paramVec(), &definitions.clpParamVec() }) {
    for (CoinParam *param : *params) {
      if (param && param->matches(field) == 1)
        return param->type() == CoinParam::paramAct;
    }
  }
  return false;
}

static bool Cbc_actionTakesFile(const std::string &name)
{
  CbcParameters &definitions = Cbc_parameterDefinitions();
  for (int code : { CbcParam::IMPORT, CbcParam::EXPORT, CbcParam::READPRIORITIES,
         CbcParam::READMIPSTART, CbcParam::READSOL, CbcParam::DEBUG,
         CbcParam::DEBUGCUTS, CbcParam::WRITEMODEL, CbcParam::WRITEPRESOLVEDMODEL,
         CbcParam::READMODEL, CbcParam::WRITESTATS, CbcParam::WRITEFEATURES,
         CbcParam::CHECKSOLUTION, CbcParam::WRITESOL, CbcParam::WRITENEXTSOL,
         CbcParam::WRITEGMPLSOL, CbcParam::WRITESOLBINARY, CbcParam::READMODEL_OLD,
         CbcParam::WRITEMODEL_OLD, CbcParam::WRITESOL_OLD,
         CbcParam::WRITEGMPLSOL_OLD, CbcParam::WRITESOLBINARY_OLD }) {
    if (definitions[code]->matches(name) == 1)
      return true;
  }
  for (int code : { ClpParam::BASISIN, ClpParam::BASISOUT, ClpParam::PARAMETRICS }) {
    if (definitions.clpParamVec()[code]->matches(name) == 1)
      return true;
  }
  return false;
}

// Returns 0 if stored, 1 if invalid, 2 if ignored (an action given a value)
static int Cbc_storeParameter(Cbc_Model *model, const char *name, const char *value)
{
  if (!name || !name[0]) {
    fprintf(stderr, "Cbc_setParam: parameter name must not be empty\n");
    return 1;
  }
  std::string key(name);
  std::string val(value ? value : "");
  // An action takes no value. Cbc_solve() would queue "-solve=dualSimplex"
  // for "solve" set to "dualSimplex": the command parser solves, then takes
  // dualSimplex for a file to read and solves again (#411).
  if (!val.empty() && Cbc_isAction(key)) {
    fprintf(stderr, "Cbc_setParam: %s is an action, not a parameter, and takes no value; %s=%s ignored\n",
      name, name, val.c_str());
    return 2;
  }
  // Validate these at setting time: LP resolves do not run the command parser.
  // Copies of the shared definitions preserve CLI matching and range checks
  // without constructing a CbcSolver on every warm-start solve.
  CbcParameters &definitions = Cbc_parameterDefinitions();
  for (int code : { CbcParam::REOPTMETHOD, CbcParam::REOPTPRESOLVE,
         CbcParam::REOPTPERTVALUE }) {
    if (definitions[code]->matches(key) != 1)
      continue;
    CbcParam parameter(*definitions[code]);
    std::string message;
    int error = 0;
    if (code == CbcParam::REOPTPERTVALUE) {
      char *end = nullptr;
      errno = 0;
      long number = strtol(val.c_str(), &end, 10);
      if (errno || end == val.c_str() || *end || number < -5000 || number > 102) {
        message = "expected an integer from -5000 to 102 (-1 means inherit)";
        error = 1;
      } else {
        error = parameter.setVal(static_cast< int >(number), &message, CoinParam::pushOff);
      }
    } else {
      error = parameter.setVal(val, &message, CoinParam::pushOff);
    }
    if (error) {
      fprintf(stderr, "Cbc_setParam: invalid %s value '%s': %s\n",
        name, val.c_str(), message.c_str());
      return 1;
    }
    key = parameter.name();
    if (code == CbcParam::REOPTMETHOD)
      model->reopt_method = static_cast< ReoptMethod >(parameter.modeVal());
    else if (code == CbcParam::REOPTPRESOLVE)
      model->reopt_presolve = parameter.modeVal() - CbcParameters::ReoptPresolveOff;
    else
      model->reopt_pert_value = parameter.intVal();
    break;
  }
  if (model->cbcOptions.find(key) == model->cbcOptions.end())
    model->vcbcOptions.push_back(key);
  model->cbcOptions[key] = val;
  return 0;
}

void CBC_LINKAGE
Cbc_setParameter(Cbc_Model *model, const char *name, const char *value)
{
  if (Cbc_storeParameter(model, name, value) == 1)
    abort();
}

int CBC_LINKAGE
Cbc_setParam(Cbc_Model *model, const char *name, const char *value)
{
  // Store the parameter. Except for reoptimization options, validation happens at solve time when the
  // command queue is processed by CbcMain1/run(). Invalid parameters
  // will produce "Unrecognized parameter" messages during solve.
  // This avoids static initialization issues with CbcParameters.
  return Cbc_storeParameter(model, name, value) ? 1 : 0;
}

int CBC_LINKAGE
Cbc_getParam(Cbc_Model *model, const char *name, char *value, int maxLen)
{
  auto it = model->cbcOptions.find(std::string(name));
  if (it != model->cbcOptions.end()) {
    strncpy(value, it->second.c_str(), maxLen - 1);
    value[maxLen - 1] = '\0';
    return 0;
  }
  // Not set explicitly — return empty
  if (maxLen > 0) value[0] = '\0';
  return 1;
}

/* Fills in array with problem name  */
void CBC_LINKAGE
Cbc_problemName(Cbc_Model *model, int maxNumberCharacters, char *array)
{
  std::string name;
  model->solver_->getStrParam(OsiProbName, name);
  strncpy(array, name.c_str(), maxNumberCharacters);
}
/* Sets problem name.  Must have \0 at end.  */
int CBC_LINKAGE
Cbc_setProblemName(Cbc_Model *model, const char *array)
{
  bool result = false;
  result = model->solver_->setStrParam(OsiProbName, array);

  return (result) ? 1 : 0;
}

int CBC_LINKAGE Cbc_status(Cbc_Model *model) {
  switch (model->lastOptimization) {
    case ModelNotOptimized:
      fprintf( stderr, "Status not available, model was not optimized yet.\n");
      abort();
      break;
    case ContinuousOptimization:
      fprintf( stderr, "Cbc_status only available for MIP models.\n");
      abort();
      break;
    case IntegerOptimization:
      return model->mipStatus;
  }

  return INT_MAX;
}


int CBC_LINKAGE Cbc_secondaryStatus(Cbc_Model *model) {
  switch (model->lastOptimization) {
    case ModelNotOptimized:
      fprintf( stderr, "Status not available, model was not optimized yet.\n");
      abort();
      break;
    case ContinuousOptimization:
      fprintf( stderr, "Cbc_status only available for MIP models.\n");
      abort();
      break;
    case IntegerOptimization:
      return model->mipSecStatus;
  }

  return INT_MAX;
}

void CBC_LINKAGE Cbc_computeFeatures(Cbc_Model *model, double *features) {
  OsiFeatures::compute(features, model->solver_);
}

CBCLIB_EXPORT int CBC_LINKAGE
Cbc_nFeatures() {
  return OsiFeatures::n;
}

const char * CBC_LINKAGE Cbc_featureName(int i) {
  return OsiFeatures::name(i);
}

/* Number of elements in matrix */
int CBC_LINKAGE
Cbc_getNumElements(Cbc_Model *model)
{
  int tmpNZCols = 0, tmpNZRows = 0;
  if (model->cStart)
    tmpNZCols = model->cStart[model->nCols];

  if (model->rStart)
    tmpNZRows = model->rStart[model->nRows];

  return model->solver_->getNumElements() +
    tmpNZCols + tmpNZRows;
}

const void * CBC_LINKAGE Cbc_conflictGraph( Cbc_Model *model ) {
  return model->solver_->getCGraph();
}

/** @brief Updates (or creates, if first time) the conflict graph
 *
 * @param model problem object
 **/
void CBC_LINKAGE Cbc_updateConflictGraph( Cbc_Model *model ) {
  Cbc_flush(model);
  model->solver_->checkCGraph();
}

int CBC_LINKAGE
Cbc_getNumIntegers(Cbc_Model *model)
{
  return model->solver_->getNumIntegers() + model->nInt;
}

// Column starts in matrix
const CoinBigIndex *CBC_LINKAGE
Cbc_getVectorStarts(Cbc_Model *model)
{
  Cbc_flush(model);

  const CoinPackedMatrix *matrix = NULL;
  matrix = model->solver_->getMatrixByCol();
  return (matrix == NULL) ? NULL : matrix->getVectorStarts();
}

// Row indices in matrix
const int *CBC_LINKAGE
Cbc_getIndices(Cbc_Model *model)
{
  Cbc_flush(model);

  const int *result = NULL;
  const CoinPackedMatrix *matrix = NULL;
  matrix = model->solver_->getMatrixByCol();
  result = (matrix == NULL) ? NULL : matrix->getIndices();

  return result;
}

// Element values in matrix
const double *CBC_LINKAGE
Cbc_getElements(Cbc_Model *model)
{
  Cbc_flush(model);

  const double *result = NULL;
  const CoinPackedMatrix *matrix = NULL;
  matrix = model->solver_->getMatrixByCol();
  result = (matrix == NULL) ? NULL : matrix->getElements();

  return result;
}
// ======================================================================

/* Pass in Callback function */
void CBC_LINKAGE
Cbc_registerCallBack(Cbc_Model *model,
  cbc_callback userCallBack)
{
  model->userCallBack = userCallBack;
}
/* Unset Callback function */
void CBC_LINKAGE
Cbc_clearCallBack(Cbc_Model *model)
{
  model->userCallBack = NULL;
}

/* length of names (0 means no names0 */
size_t CBC_LINKAGE
Cbc_maxNameLength(Cbc_Model *model)
{
  size_t result = 0;
  OsiSolverInterface::OsiNameVec const &rownames = model->solver_->getRowNames();
  for (size_t i = 0; i < rownames.size(); i++) {
    if (rownames[i].length() > result)
      result = rownames[i].length();
  }
  OsiSolverInterface::OsiNameVec const &colnames = model->solver_->getColNames();
  for (size_t i = 0; i < colnames.size(); i++) {
    if (colnames[i].length() > result)
      result = colnames[i].length();
  }

  // go trough buffered names also
  for ( size_t i=0 ; (i<(size_t)model->nCols) ; ++i )
    result = std::max( result, strlen(model->cNames+model->cNameStart[i]) );

  for ( size_t i=0 ; (i<(size_t)model->nRows) ; ++i )
    result = std::max( result, strlen(model->rNames+model->rNameStart[i]) );

  return result;
}

void CBC_LINKAGE
Cbc_getRowName(Cbc_Model *model, int iRow, char *name, size_t maxLength)
{
  VALIDATE_ROW_INDEX( iRow, model );

  if (iRow < model->solver_->getNumRows()) {
    std::string rowname = model->solver_->getRowName(iRow);
    strncpy(name, rowname.c_str(), maxLength);
    name[maxLength - 1] = '\0';
  } else {
    int idxRowBuffer = iRow - model->solver_->getNumRows();
    strncpy( name, model->rNames+model->rNameStart[idxRowBuffer], maxLength );
  }
}

void CBC_LINKAGE
Cbc_getColName(Cbc_Model *model, int iColumn, char *name, size_t maxLength)
{
  VALIDATE_COL_INDEX( iColumn, model );

  if (iColumn < model->solver_->getNumCols()) {
    std::string colname = model->solver_->getColName(iColumn);
    strncpy(name, colname.c_str(), maxLength);
    name[maxLength - 1] = '\0';
  } else {
    int idxColBuffer = iColumn - model->solver_->getNumCols();
    strncpy( name, model->cNames+model->cNameStart[idxColBuffer], maxLength );
  }

}

void CBC_LINKAGE
Cbc_setColName(Cbc_Model *model, int iColumn, const char *name)
{
  VALIDATE_COL_INDEX( iColumn, model );

  Cbc_flush(model);
  OsiClpSolverInterface *solver = model->solver_;
  std::string previousName = solver->getColName(iColumn);
  solver->setColName(iColumn, name);

  if (!model->colNameIndex)
    return;
  NameIndex &colNameIndex = *((NameIndex  *)model->colNameIndex);
  NameIndex::iterator it = colNameIndex.find(previousName);
  if (it!=colNameIndex.end())
    colNameIndex.erase(it);
  colNameIndex[name] = iColumn;
}

void CBC_LINKAGE
Cbc_setRowName(Cbc_Model *model, int iRow, const char *name)
{
  VALIDATE_ROW_INDEX( iRow, model );

  Cbc_flush(model);
  OsiClpSolverInterface *solver = model->solver_;
  std::string previousName = solver->getRowName(iRow);
  solver->setRowName(iRow, name);

  if (!model->rowNameIndex)
    return;
  NameIndex &rowNameIndex = *((NameIndex  *)model->rowNameIndex);
  NameIndex::iterator it = rowNameIndex.find(std::string(previousName));
  if (it!=rowNameIndex.end())
    rowNameIndex.erase(it);
  rowNameIndex[name] = iRow;
}

void CBC_LINKAGE
Cbc_setSolveRelax(Cbc_Model *model, char solveOnlyRelax)
{
  model->relax_ = solveOnlyRelax;
}

static int cbc_callb(CbcModel *cbcModel, int whereFrom) {
#ifdef CBC_C_INTERFACE_DEBUG_PARAMS
  /* whereFrom==3: just before B&B starts, after CbcMain1 has processed all
   * inputQueue tokens and built babModel_ (a copy of model_).  The callback
   * receives babModel_, so values shown here are what CBC will actually use.
   *
   * Caveat: MULTIPLEROOTS is applied to babModel_ AFTER this point (line ~8241
   * in CbcSolver.cpp), so its value below reflects babModel_'s initial copy
   * from model_, not the final applied value from parameters[MULTIPLEROOTS].
   */
  if (whereFrom == 3) {
    fprintf(stderr, "[CBC_C_INTERFACE_DEBUG_PARAMS] CbcModel state before B&B:\n");
    fprintf(stderr, "  numberStrong          = %d\n", cbcModel->numberStrong());
    fprintf(stderr, "  numberBeforeTrust     = %d\n", cbcModel->numberBeforeTrust());
    fprintf(stderr, "  maxCutPassesAtRoot    = %d\n", cbcModel->getMaximumCutPassesAtRoot());
    fprintf(stderr, "  maxCutPasses(in-tree) = %d\n", cbcModel->getMaximumCutPasses());
    fprintf(stderr, "  maximumSavedSolutions = %d\n", cbcModel->maximumSavedSolutions());
    fprintf(stderr, "  multipleRootTries     = %d\n", cbcModel->getMultipleRootTries());
    fprintf(stderr, "  maxNodes              = %d\n", cbcModel->getMaximumNodes());
    fprintf(stderr, "  maxSolutions          = %d\n", cbcModel->getMaximumSolutions());
    fprintf(stderr, "  integerTolerance      = %g\n",
            cbcModel->getDblParam(CbcModel::CbcIntegerTolerance));
    fprintf(stderr, "  allowableGap          = %g\n",
            cbcModel->getDblParam(CbcModel::CbcAllowableGap));
    ClpSimplex *clp = dynamic_cast<OsiClpSolverInterface *>(
        cbcModel->solver())->getModelPtr();
    fprintf(stderr, "  clp perturbation      = %d\n", clp->perturbation());
    fprintf(stderr, "  clp smallElement      = %g\n", clp->getSmallElementValue());
    fprintf(stderr, "  clp dualTolerance     = %g\n", clp->dualTolerance());
    fprintf(stderr, "  clp primalTolerance   = %g\n", clp->primalTolerance());
  }
#endif

  (void)cbcModel;

  return 0;
}

// adds all sos objects to the current cbcModel_ object
static void Cbc_addAllSOS( Cbc_Model *model, CbcModel &cbcModel );

// adds mipstart if available
static void Cbc_addMS( Cbc_Model *model, CbcModel &cbcModel  );

// Maps the post-solve status of solver/clps onto the Cbc_solveLinearProgram()/
// Cbc_resolve() return codes (0 optimal, 1 stopped/truncated, 2 infeasible,
// 3 unbounded, -1 unexpected) and updates model's cached solution (x, row
// activity, slacks, objective value) accordingly. Shared by the warm-start
// (resolve()) and both cold-start solve paths below.
static int Cbc_mapLpResult(Cbc_Model *model, OsiClpSolverInterface *solver, ClpSimplex *clps)
{
  if (solver->isProvenOptimal()) {
    model->obj_value = solver->getObjValue();
    model->x = solver->getColSolution();
    model->rActv = solver->getRowActivity();
    Cbc_updateSlack(model, solver->getRowActivity());
    model->rSlk = model->slack->data();
    return 0;
  }
  {
    const bool timeLimitHit = (clps->status() == 3 && clps->secondaryStatus() == 9);
    const bool truncated = timeLimitHit || solver->isIterationLimitReached();
    if (truncated) {
      const bool pFeas = clps->primalFeasible();
      const bool dFeas = clps->dualFeasible();
      if (pFeas || dFeas)
        model->obj_value = solver->getObjValue();
      if (pFeas) {
        model->x = solver->getColSolution();
        model->rActv = solver->getRowActivity();
        Cbc_updateSlack(model, solver->getRowActivity());
        model->rSlk = model->slack->data();
      }
      return 1;
    }
  }
  if (solver->isProvenDualInfeasible())
    return 3;
  if (solver->isProvenPrimalInfeasible())
    return 2;
  if (solver->isAbandoned()) {
    fprintf(stderr, "Error while solving the linear program.\n");
    fflush(stdout); fflush(stderr);
    abort();
  }
  return -1;
}

// Installs the configured dual simplex pivot algorithm (DualPivot parameter)
// directly on clps. This is independent of *how* the LP reaches optimality
// (warm-started resolve() or a cold ClpSolve-driven solve simply continues
// with whatever pivot algorithm is currently installed), so it is applied
// unconditionally before either path runs below.
//
// Because it runs before *every* solve -- including each Cbc_resolve() -- it
// overwrites whatever pivot rule is currently installed. That matters for
// DBL_PARAM_PSI: a positive psi asks for Positive Edge pivoting, which the
// cold path requests via the "-psi" token, and which CbcSolver implements by
// *wrapping* the installed pivot rules in their PE variants (see
// applyPositiveEdge() in CbcSolver.cpp). Re-installing a plain
// ClpDualRowSteepest here would silently strip that wrapper off the dual side
// on the first reoptimization while leaving the primal side wrapped, so the
// requested pivot rule would apply to the root LP only, asymmetrically, and
// never to any of the reoptimizations. Unlike the one-shot overrides CbcSolver
// protects with ClpProtectedLpSettings (which exist purely to speed up a single
// root solve and are deliberately rolled back afterwards), psi is a persistent
// user-requested setting, so it must be re-asserted rather than restored away.
static void Cbc_applyDualPivot(Cbc_Model *model, ClpSimplex *clps)
{
  // Mirrors applyPositiveEdge()'s convention: PE is active only for psi > 0.
  // DBL_PARAM_PSI defaults to -1.0, following the sign convention of Clp's own
  // ClpParam::PSI default (-0.5): negative means "PE off, remembering |psi| as
  // the factor to use if it is switched on". That is why DP_PESteepest passes
  // fabs() -- it honors an explicitly selected PE pivot even while psi is still
  // at that negative default.
  const double psi = model->dbl_param[DBL_PARAM_PSI];
  const bool positiveEdge = (psi > 0.0);

  // Three of the five choices are steepest edge differing only in
  // ClpDualRowSteepest's mode, so they share the single install below rather
  // than repeating the PE/plain branch five times. -1 means "handled inline".
  int steepestMode = -1;
  switch (model->dualp) {
    case DP_Auto:
      steepestMode = 3;
      break;
    case DP_Partial: // steepest, but examining only a subset of the choices
      steepestMode = 2;
      break;
    case DP_Steepest:
      // ClpDualRowSteepest's own default mode, named explicitly so the PE
      // variant wraps that same mode rather than ClpPEDualRowSteepest's
      // independently-defaulted one.
      steepestMode = ClpDualRowSteepest().mode();
      break;
    case DP_Dantzig:
      if (positiveEdge) {
        ClpPEDualRowDantzig p(psi);
        clps->setDualRowPivotAlgorithm(p);
      } else {
        ClpDualRowDantzig dantzig;
        clps->setDualRowPivotAlgorithm(dantzig);
      }
      break;
    case DP_PESteepest: {
      // Explicitly selected PE, so it applies even while psi is still at its
      // negative "PE off" default -- hence fabs() to recover the factor.
      ClpPEDualRowSteepest p(fabs(psi));
      clps->setDualRowPivotAlgorithm(p);
      break;
    }
  }
  if (steepestMode >= 0) {
    if (positiveEdge) {
      ClpPEDualRowSteepest p(psi, steepestMode);
      clps->setDualRowPivotAlgorithm(p);
    } else {
      ClpDualRowSteepest steep(steepestMode);
      clps->setDualRowPivotAlgorithm(steep);
    }
  }

  // The primal column pivot is left untouched deliberately: the C interface
  // exposes no parameter selecting one (there is no PrimalPivot counterpart to
  // DualPivot), so whatever is installed is either Clp's default or the PE
  // variant the cold path's "-psi" token already produced -- and in the latter
  // case it is already what psi asks for, so there is nothing to re-assert.
}

// Wraps a single Clp solve call (initialSolve() for a cold solve, or
// resolve() for warm-start reoptimization) with a CbcRootLpEventHandler
// (modern tabular progress output), active only when the configured log
// level is >= 1. Shared by the legacy cold-solve path (Cbc_solveLPColdLegacy)
// and the warm-start resolve() path in Cbc_solveLinearProgram(), so both
// solve modes use the same modern output format when verbosity is enabled.
template < typename SolveFn >
static void Cbc_withRootLpProgress(Cbc_Model *model, OsiClpSolverInterface *solver,
  ClpSimplex *clps, SolveFn &&solveFn)
{
  const int lpLogLevel = model->int_param[INT_PARAM_LOG_LEVEL];
  CbcRootLpEventHandler *lpProgressHandler = nullptr;
  int savedClpLogLevel = -1;
  if (lpLogLevel >= 1) {
    savedClpLogLevel = clps->logLevel();
    clps->setLogLevel(0);
    lpProgressHandler = new CbcRootLpEventHandler(
      solver->messageHandler(), lpLogLevel, /*iterFreq=*/0, /*timeFreq=*/5.0);
    clps->passInEventHandler(lpProgressHandler);
    delete lpProgressHandler;
    lpProgressHandler = dynamic_cast< CbcRootLpEventHandler * >(clps->eventHandler());
  }

  solveFn();

  if (savedClpLogLevel >= 0) {
    if (lpProgressHandler)
      lpProgressHandler->printFinalStatus();
    clps->setLogLevel(savedClpLogLevel);
    ClpEventHandler defaultHandler;
    clps->passInEventHandler(&defaultHandler);
  }
}

// Cold "from scratch" LP solve for the two legacy method/option combinations
// CbcSolver's applyLpMethod()/runSolveContinuous() cannot express through its
// public parameter surface: LPM_BarrierNoCross (no CbcParameters knob exists
// for barrier-without-crossover) and LPR_NoDualReds (the "switch off dual
// reductions in presolve" ClpSolve special option isn't reachable from a
// CbcParameters-driven solve either). Every other LP method is handled by
// Cbc_solveLPColdViaCbcSolver() below.
static int Cbc_solveLPColdLegacy(Cbc_Model *model, OsiClpSolverInterface *solver, ClpSimplex *clps)
{
  ClpSolve clpOptions;
  if (model->red_type == LPR_NoDualReds)
    clpOptions.setSpecialOption(5, 1); // switch off dual reductions in presolve

  switch (model->lp_method) {
    case LPM_Primal:
      if (model->int_param[INT_PARAM_IDIOT] > 0)
        clpOptions.setSpecialOption(1, 2, model->int_param[INT_PARAM_IDIOT]);
      clpOptions.setSolveType(ClpSolve::usePrimal);
      break;
    case LPM_Barrier:
      clpOptions.setSolveType(ClpSolve::useBarrier);
      clpOptions.setSpecialOption(4, 4);
      break;
    case LPM_BarrierNoCross:
      clpOptions.setSolveType(ClpSolve::useBarrierNoCross);
      break;
    default:
      clpOptions.setSolveType(ClpSolve::useDual);
      break;
  }
  solver->setSolveOptions(clpOptions);

  Cbc_withRootLpProgress(model, solver, clps, [&]() { solver->initialSolve(); });

  return Cbc_mapLpResult(model, solver, clps);
}


// Cold "from scratch" LP solve for the common case: delegates method
// selection (dual/primal/barrier/auto/racing/recommend) and the actual solve
// to CbcSolver::applyLpMethod() directly -- the same option-translation/
// solve logic used internally by the `cbc` command line's -initialSolve/
// -dualSimplex/-primalSimplex/-barrier actions and by the root-LP solve in
// the BAB pipeline -- so any new LP solution method added there (e.g. LP
// racing, the ML-recommended configuration) is automatically available here
// too, without duplicating any of that setup/solve logic.
//
// Deliberately calls applyLpMethod() directly instead of going through
// CbcSolver::run()'s "-initialSolve" action (which dispatches to
// runSolveContinuous()): the latter unconditionally also runs
// preRootLPStrenghtening() (bound propagation + clique merging "before")
// first, which is inappropriate for a plain LP-relaxation solve --
// Cbc_C_Interface.h documents that Cbc_solveLinearProgram()/Cbc_resolve()
// "only solve the LP relaxation as-is and no longer perform bound-tightening
// preprocessing". Left enabled, that preprocessing silently mutates results
// in ways callers don't expect:
//  - Clique strengthening (CglCliqueStrengthening::strengthenCliques())
//    calls solver->deleteRows() directly on `solver` -- the model's own
//    persistent OsiSolverInterface, not a clone (see assignSolver() below)
//    -- permanently shrinking the caller's constraint matrix and corrupting
//    row indices for any later access (e.g. Model.copy()/constr.expr in
//    python-mip).
//  - Bound propagation tightens variable bounds directly from rows (e.g.
//    turning "x >= b" into a column lower bound), which can make those rows
//    non-binding at the LP optimum -- so their dual price reads as 0 instead
//    of the true shadow price, breaking algorithms that rely on duals (e.g.
//    column generation pricing).
// applyLpMethod() is the documented, supported entry point for this exact
// use case ("expose[d] here so the exact same, fully-configured root-LP
// solve can be triggered directly on an arbitrary OsiClpSolverInterface --
// e.g. one owned by an external caller such as the C interface"), and never
// touches bound propagation/clique strengthening -- those were extracted
// into the separate preRootLPStrenghtening() step precisely so callers like
// this one can opt out of them while still reusing the LP-method/racing/
// ClpSolve-option logic.
//
// Builds a throwaway CbcSolver wrapping `solver` directly via assignSolver()
// (never a clone): the resulting optimal basis stays in `solver` itself --
// the very OsiClpSolverInterface stored in the C interface -- so it remains
// available for later reoptimization (e.g. via Cbc_resolve()). The throwaway
// CbcModel/CbcSolver is marked setModelOwnsSolver(false) so destroying it at
// the end of this function never deletes `solver`.
static int Cbc_solveLPColdViaCbcSolver(Cbc_Model *model, OsiClpSolverInterface *solver, ClpSimplex *clps)
{
  CbcSolver cbcSolver;
  {
    OsiSolverInterface *tmp = solver;
    cbcSolver.model()->assignSolver(tmp, false);
  }
  cbcSolver.model()->setModelOwnsSolver(false);
  cbcSolver.initialize();
  cbcSolver.parameters().disableWelcomePrinting();
  cbcSolver.model()->setUseElapsedTime(model->int_param[INT_PARAM_ELAPSED_TIME] == 1);

  // Capture the search start time before applyLpMethod() runs. LP racing reads
  // it through CbcModel::getCurrentSeconds() to timestamp its progress rows,
  // and getCurrentSeconds() subtracts CbcStartSeconds from the current clock --
  // so leaving it at 0 makes every racing progress row report raw epoch seconds
  // instead of an elapsed time. CbcSolver::solveInitialLp() does this for the
  // command-line/BAB paths, but this function deliberately bypasses it (see the
  // doc comment above), so the same guard is needed here.
  if (!cbcSolver.model()->getDblParam(CbcModel::CbcStartSeconds))
    cbcSolver.model()->setDblParam(CbcModel::CbcStartSeconds,
      cbcSolver.model()->useElapsedTime() ? CoinGetTimeOfDay() : CoinCpuTime());

  std::deque< std::string > inputQueue;
  auto addParamD = [&](const char *n, double v) {
    char buf[64]; snprintf(buf, sizeof(buf), "%.17g", v);
    inputQueue.push_back(std::string("-") + n + "=" + buf);
  };
  auto addParamI = [&](const char *n, int v) {
    char buf[32]; snprintf(buf, sizeof(buf), "%d", v);
    inputQueue.push_back(std::string("-") + n + "=" + buf);
  };

  const double timeLimit = model->dbl_param[DBL_PARAM_TIME_LIMIT];
  addParamD("sec", timeLimit >= COIN_DBL_MAX ? 1.0e12 : timeLimit);
  if (model->int_param[INT_PARAM_MAX_ITER] != INT_MAX)
    addParamI("maxIt", model->int_param[INT_PARAM_MAX_ITER]);
  addParamD("dualT", model->dbl_param[DBL_PARAM_DUAL_TOL]);
  addParamD("primalT", model->dbl_param[DBL_PARAM_PRIMAL_TOL]);
  addParamI("log", model->int_param[INT_PARAM_LOG_LEVEL]);
  addParamI("randomS", model->int_param[INT_PARAM_RANDOM_SEED]);
  addParamI("pertV", model->int_param[INT_PARAM_PERT_VALUE]);
  if (model->int_param[INT_PARAM_IDIOT] != -1)
    addParamI("idiot", model->int_param[INT_PARAM_IDIOT]);
  if (model->dbl_param[DBL_PARAM_PSI] > 0.0)
    addParamD("psi", model->dbl_param[DBL_PARAM_PSI]);
  // Thread count: applyLpMethod() reads CbcParam::THREADS to decide whether LP
  // racing can run at all (it needs >= 2, and raises a CoinError otherwise) and
  // how many racing threads to start, as well as which way -lpMethod=auto
  // resolves (racing when >= 2, the sequential ML recommendation when == 1).
  // Without forwarding it here, every LP-relaxation solve saw THREADS unset and
  // so behaved as single-threaded regardless of INT_PARAM_THREADS -- which made
  // LPM_Racing (documented in Cbc_C_Interface.h as "Requires at least 2 threads
  // (INT_PARAM_THREADS)") unreachable through the C interface.
  //
  // lpThreads is the count applyLpMethod() will actually see, so that the
  // racing precondition below is checked against the same number rather than
  // against the requested one: in a build without CBC_THREAD the token is not
  // forwarded at all, THREADS stays at its default and racing is impossible no
  // matter what INT_PARAM_THREADS asks for. Mirrors applyLpMethod()'s own
  // computation, which reads THREADS modulo 100 (values >= 100 encode extra
  // B&B behaviour).
  int lpThreads = 1;
#ifdef CBC_THREAD
  if (model->int_param[INT_PARAM_THREADS] >= 1) {
    addParamI("threads", model->int_param[INT_PARAM_THREADS]);
    lpThreads = std::max(1, model->int_param[INT_PARAM_THREADS] % 100);
  }
#endif

  // Dual pivot is applied directly on clps by Cbc_applyDualPivot() (called
  // by the caller before this function), so it is not repeated here as an
  // inputQueue token -- applyLpMethod() never overrides an already-installed
  // pivot algorithm unless psi > 0 (Positive Edge wrapping), which is honored
  // above via the -psi token.

  static const char *lpmKwd[] = {
    "auto", "dual", "primal", "barrier", "barrier", "racing", "recommend"
  }; // index 4 (LPM_BarrierNoCross) is unreachable here -- routed to
     // Cbc_solveLPColdLegacy() by the caller instead.
  int lpMethod = model->lp_method;

  // LP racing needs at least two threads to race with; applyLpMethod() treats
  // being asked for it with one thread as a hard error (CoinError). Reaching
  // that from here would abort the whole process -- including an embedding
  // interpreter such as python-mip's -- over what is only a mis-set parameter,
  // so the combination is resolved here instead: fall back to the sequential
  // sibling method ("recommend", exactly what applyLpMethod() itself selects
  // for -lpMethod=auto when a single thread is available) and say so once.
  if (lpMethod == LPM_Racing && lpThreads < 2) {
    if (model->int_param[INT_PARAM_LOG_LEVEL] >= 1) {
      fprintf(stderr, "Cbc_solveLinearProgram: LP racing needs at least 2 "
        "threads (INT_PARAM_THREADS is %d); using the sequential recommended "
        "LP method instead.\n", model->int_param[INT_PARAM_THREADS]);
      fflush(stderr);
    }
    lpMethod = LPM_Recommend;
  }
  inputQueue.push_back(std::string("-lpMethod=") + lpmKwd[lpMethod]);

  // No action token (e.g. "-initialSolve") is pushed here: run() below is
  // used only to parse the parameter-setting tokens above into
  // cbcSolver.parameters()/doIdiot_/doSprint_ -- ending the queue with
  // "-quit" so it returns immediately without executing any solve action
  // (in particular, without dispatching to runSolveContinuous(), which
  // would otherwise unconditionally also run preRootLPStrenghtening() --
  // see this function's doc comment above). The actual solve is triggered
  // explicitly below via applyLpMethod(), which reads its configuration
  // from those same already-set parameters.
  inputQueue.push_back("-quit");

  // The single unified LP-solve entry point (model-level LP settings, LP
  // racing, full ClpSolve solve with all configured options) -- see this
  // function's doc comment above for why this is called directly instead of
  // via CbcSolver::run()'s "-initialSolve" action. Operates directly on
  // `solver` (passed explicitly rather than relying on
  // cbcSolver.model()->solver(), even though they are the same object here).
  //
  // Both calls are guarded: applyLpMethod() reports invalid LP-method/thread
  // combinations by throwing CoinError (e.g. lpMethod=racing with a single
  // thread), and an exception thrown across this C boundary would otherwise
  // reach an extern "C" frame and terminate the process with nothing but
  // "terminate called after throwing an instance of 'CoinError'". Translating
  // it into a legible diagnostic first matches how Cbc_solve() below handles
  // the same class of error.
  //
  // applyLpMethod() solves with Clp's own message handler. Neither -log nor
  // CbcSolver::initialize() sets its log level, so set it here for the solve.
  const int savedClpLogLevel = clps->logLevel();
  try {
    cbcSolver.run(inputQueue);
    clps->setLogLevel(model->int_param[INT_PARAM_LOG_LEVEL]);
    cbcSolver.applyLpMethod(solver, -1);
    clps->setLogLevel(savedClpLogLevel);
  } catch (CoinError &e) {
    fprintf(stderr, "%s ERROR: %s::%s, %s\n", "Cbc_solveLinearProgram",
      e.className().c_str(), e.methodName().c_str(), e.message().c_str());
    fflush(stdout); fflush(stderr);
    abort();
  }

  // applyLpMethod() solves via ClpSimplex::initialSolve()/racing directly
  // (not OsiClpSolverInterface::initialSolve()), so `solver`'s own
  // lastAlgorithm_ tracking is never updated by that call. Without this,
  // solver->basisIsAvailable() would stay permanently false and every
  // subsequent Cbc_resolve()/warm-start call above would silently fall back
  // to a full cold solve instead of reusing the basis just computed here.
  // Unlike the previous "-initialSolve"-via-run() version of this function,
  // applyLpMethod() is always actually invoked above (no bound-propagation-
  // skip case can occur here any more, since that preprocessing step is no
  // longer run in this path at all), so this is now unconditional.
  solver->setLastAlgorithm(1);

  return Cbc_mapLpResult(model, solver, clps);
}

// Cbc_solve() queues the parameters set by name (Cbc_setParameter(),
// Cbc_setParam()) after the typed ones, so the named ones win. The LP solve
// below does not run the command parser: it reads the typed values. So, while
// it runs, this puts the values set by name in place of the typed ones for
// the settings the LP solve applies itself, and puts the typed ones back
// afterwards (#512). A value that is not a number, or is out of the range the
// command line accepts, is ignored; Cbc.jl, for one, unsets a parameter by
// setting it to such a value.
class Cbc_NamedLpSettings {
public:
  explicit Cbc_NamedLpSettings(Cbc_Model *model)
    : model_(model)
  {
    if (model->vcbcOptions.empty())
      return;
    // Where two names set the same value, the later, LP-specific one wins
    static const struct {
      bool clp; // a ClpParam code, else a CbcParam code
      int code;
      int which; // a DblParam for a double parameter, else an IntParam
    } settings[] = {
      { true, ClpParam::PRIMALTOLERANCE, DBL_PARAM_PRIMAL_TOL },
      { true, ClpParam::DUALTOLERANCE, DBL_PARAM_DUAL_TOL },
      { true, ClpParam::ZEROTOLERANCE, DBL_PARAM_ZERO_TOL },
      { false, CbcParam::TIMELIMIT, DBL_PARAM_TIME_LIMIT }, // seconds
      { true, ClpParam::TIMELIMIT, DBL_PARAM_TIME_LIMIT }, // lpseconds
      { true, ClpParam::MAXITERATION, INT_PARAM_MAX_ITER },
      { false, CbcParam::LOGLEVEL, INT_PARAM_LOG_LEVEL },
      { false, CbcParam::LPLOGLEVEL, INT_PARAM_LOG_LEVEL },
      { true, ClpParam::PERTVALUE, INT_PARAM_PERT_VALUE },
      { true, ClpParam::RANDOMSEED, INT_PARAM_RANDOM_SEED },
    };
    CbcParameters &definitions = Cbc_parameterDefinitions();
    for (const auto &setting : settings) {
      const CoinParam *def = setting.clp
        ? static_cast< const CoinParam * >(definitions.clpParameters()[setting.code])
        : static_cast< const CoinParam * >(definitions[setting.code]);
      // The last of the names that match, as the command parser would see it
      const std::string *value = NULL;
      for (const std::string &key : model->vcbcOptions) {
        const size_t start = key.find_first_not_of('-');
        if (start != std::string::npos && def->matches(key.substr(start)) == 1)
          value = &model->cbcOptions[key];
      }
      if (!value)
        continue;
      const char *text = value->c_str();
      char *end = NULL;
      errno = 0;
      if (def->type() == CoinParam::paramDbl) {
        const double v = strtod(text, &end);
        if (!errno && end != text && !*end && v >= def->lowerDblVal() && v <= def->upperDblVal()) {
          saved_.push_back({ true, setting.which, model->dbl_param[setting.which] });
          model->dbl_param[setting.which] = v;
        }
      } else {
        const long v = strtol(text, &end, 10);
        if (!errno && end != text && !*end && v >= def->lowerIntVal() && v <= def->upperIntVal()) {
          saved_.push_back({ false, setting.which, static_cast< double >(model->int_param[setting.which]) });
          model->int_param[setting.which] = static_cast< int >(v);
        }
      }
    }
  }
  ~Cbc_NamedLpSettings()
  {
    for (auto it = saved_.rbegin(); it != saved_.rend(); ++it) {
      if (it->dbl)
        model_->dbl_param[it->which] = it->value;
      else
        model_->int_param[it->which] = static_cast< int >(it->value);
    }
  }

private:
  Cbc_Model *model_;
  struct Saved {
    bool dbl;
    int which;
    double value;
  };
  std::vector< Saved > saved_;
};

int CBC_LINKAGE
Cbc_solveLinearProgram(Cbc_Model *model)
{
  Cbc_flush( model );
  Cbc_NamedLpSettings namedSettings(model);
  OsiClpSolverInterface *solver = model->solver_;
  ClpSimplex *clps = solver->getModelPtr();
  assert(clps);

  // Tolerances, limits and log level: apply regardless of warm/cold path.
  solver->setDblParam( OsiPrimalTolerance, model->dbl_param[DBL_PARAM_PRIMAL_TOL]);
  solver->setDblParam( OsiDualTolerance, model->dbl_param[DBL_PARAM_DUAL_TOL]);
  // Perturbation, likewise: it is read by every simplex call, so it must be in
  // effect on the warm-start resolve() path and the legacy cold path too --
  // not just where it happens to be forwarded as a "-pertV" token (see
  // Cbc_solveLPColdViaCbcSolver()). Clp's own default is 100 ("off") whereas
  // Cbc's tuned default is the mild 50 that fast warm-started reoptimization
  // relies on, so leaving this to the cold path alone means:
  //   - a reoptimize following a legacy cold solve (LPR_NoDualReds /
  //     LPM_BarrierNoCross, neither of which sets perturbation) runs with
  //     perturbation off, and
  //   - a Cbc_setIntParam(INT_PARAM_PERT_VALUE) issued after the first solve
  //     is silently ignored on every subsequent Cbc_resolve().
  // Setting it here makes INT_PARAM_PERT_VALUE authoritative on all paths.
  clps->setPerturbation(model->int_param[INT_PARAM_PERT_VALUE]);
  clps->setSmallElementValue(model->dbl_param[DBL_PARAM_ZERO_TOL]);
  clps->setRandomSeed( model->int_param[INT_PARAM_RANDOM_SEED] );
  solver->messageHandler()->setLogLevel( model->int_param[INT_PARAM_LOG_LEVEL] );
  // Time limit, in whichever clock INT_PARAM_ELAPSED_TIME selects. Mirrors
  // CbcSolver's applyClpTimeLimit()/clearClpTimeLimits() pair, and matters on
  // both counts:
  //   - ClpSimplex keeps CPU and wall-clock deadlines in two separate
  //     parameters, each with -1.0 as its sole "no limit" sentinel, and
  //     hitMaximumIterations() tests both. Setting only the CPU one meant
  //     INT_PARAM_ELAPSED_TIME (which defaults to 1, i.e. wall clock) was
  //     silently ignored for LP solves. Under LP racing that is not a cosmetic
  //     difference: CPU time accrues once per racing thread, so a budget of N
  //     seconds was being enforced after roughly N/threads seconds of wall
  //     time. The unselected clock is cleared rather than left alone so that
  //     lowering the limit, or switching clocks, between two resolves cannot
  //     leave a stale deadline from the previous solve still armed.
  //   - COIN_DBL_MAX ("no limit" in the C interface) is not Clp's sentinel:
  //     setMaximumSeconds() stores value + CoinCpuTime() for any value >= 0,
  //     so the default limit landed as a finite-but-astronomical deadline that
  //     only failed to trigger because hitMaximumIterations() happens to skip
  //     CPU deadlines >= 4.0e7. Passing -1.0 states "no limit" outright.
  const double lpTimeLimit = model->dbl_param[DBL_PARAM_TIME_LIMIT];
  const double lpBudget = (lpTimeLimit >= COIN_DBL_MAX) ? -1.0 : lpTimeLimit;
  if (model->int_param[INT_PARAM_ELAPSED_TIME] == 1) {
    clps->setMaximumWallSeconds(lpBudget);
    clps->setMaximumSeconds(-1.0);
  } else {
    clps->setMaximumSeconds(lpBudget);
    clps->setMaximumWallSeconds(-1.0);
  }
  clps->setMaximumIterations(model->int_param[INT_PARAM_MAX_ITER]);

  if (! cbc_annouced) {
    CbcOutput::printSolverHeader(solver->messageHandler(),
      model->int_param[INT_PARAM_LOG_LEVEL]);
    cbc_annouced = 1;
  }

  // Whether *any* solve (LP or MIP root relaxation) has happened on this
  // model since creation or the last Cbc_reset(): if so, `solver` already
  // holds a usable warm-start basis and a cheap resolve() should be used
  // instead of a full cold solve, regardless of what solver->basisIsAvailable()
  // reports. basisIsAvailable() is NOT a reliable signal for this: Osi
  // deliberately sets lastAlgorithm_ = 999 (making basisIsAvailable() return
  // false) on any bound change that could invalidate the *guaranteed-optimal*
  // status of the current solution (see OsiClpSolverInterface::setColLower/
  // setColUpper) -- but the underlying basis object is still perfectly usable
  // as a warm start for resolve(), it just isn't known to still be optimal.
  // Using basisIsAvailable() alone here would make every reoptimization after
  // a bound/row change silently fall back to an expensive full cold solve.
  const bool priorSolveExists = (model->lastOptimization != ModelNotOptimized);

  model->lastOptimization = ContinuousOptimization;

  // Nothing loaded at all (no rows, no columns, no matrix): the LP code
  // below assumes a matrix and crashed here. Report an abandoned solve
  // instead, so that the status queries still answer.
  if (!solver->getNumCols() && !solver->getNumRows() && !clps->matrix()) {
    if (model->int_param[INT_PARAM_LOG_LEVEL] > 0) {
      fflush(stdout);
      fprintf(stderr, "No problem loaded, nothing to solve.\n");
      fflush(stderr);
    }
    clps->setProblemStatus(4);
    return -1;
  }

  // Dual pivot algorithm choice: applies whether we warm-start (resolve())
  // or cold-start below.
  Cbc_applyDualPivot(model, clps);

  if (priorSolveExists || solver->basisIsAvailable()) {
    int threads = 0;
#ifdef CBC_THREAD
    threads = model->int_param[INT_PARAM_THREADS];
#endif
    try {
      CbcSolver::configureReoptimization(solver,
        static_cast< CbcParameters::ReoptMethod >(model->reopt_method),
        model->reopt_pert_value, model->reopt_presolve, threads);
    } catch (CoinError &e) {
      fprintf(stderr, "Cbc_resolve ERROR: %s\n", e.message().c_str());
      fflush(stderr);
      return -1;
    }
    Cbc_withRootLpProgress(model, solver, clps, [&]() { solver->resolve(); });
    return Cbc_mapLpResult(model, solver, clps);
  }

  if (model->lp_method == LPM_BarrierNoCross || model->red_type == LPR_NoDualReds)
    return Cbc_solveLPColdLegacy(model, solver, clps);

  return Cbc_solveLPColdViaCbcSolver(model, solver, clps);
}

int CBC_LINKAGE
Cbc_resolve(Cbc_Model *model)
{
  // Functionally the same operation as Cbc_solveLinearProgram(): warm-start
  // reoptimization when a basis is available, otherwise a full cold-start
  // solve honoring the configured LP method.
  return Cbc_solveLinearProgram(model);
}

void Cbc_updateSlack( Cbc_Model *model, const double *ractivity ) {
  if (model->slack == NULL) {
    model->slack = new std::vector<double>();
  }
  model->slack->resize(Cbc_getNumRows(model));

  double *slack_ = VEC_PTR(model->slack);

  int nRows = model->solver_->getNumRows();
  const char *sense = model->solver_->getRowSense();
  const double *rrhs = model->solver_->getRightHandSide();
  for ( int i=0 ; (i<nRows) ; ++i ) {
    const double rhs = rrhs[i];
    const double activity = ractivity[i];
    switch (sense[i]) {
      case 'L':
        slack_[i] = rhs-activity;
        break;
      case 'G':
        slack_[i] = activity-rhs;
        break;
      case 'E':
        slack_[i] = fabs(activity-rhs);
        break;
      case 'R':
        slack_[i] = std::min( model->solver_->getRowUpper()[i] - activity,
                         activity - model->solver_->getRowLower()[i] );
        break;
    }
  }
}


void CBC_LINKAGE Cbc_strengthenPacking(Cbc_Model *model) {
  Cbc_flush(model);
  OsiClpSolverInterface *solver = model->solver_;
  CglCliqueStrengthening clqStr(solver);
  if (clqStr.messageHandler())
    clqStr.messageHandler()->setLogLevel(model->int_param[INT_PARAM_LOG_LEVEL]);
  clqStr.strengthenCliques();
}

void CBC_LINKAGE
Cbc_strengthenPackingRows(Cbc_Model *model, size_t n, const size_t rows[])
{
  Cbc_flush(model);
  OsiClpSolverInterface *solver = model->solver_;
  CglCliqueStrengthening clqStr(solver);
  if (clqStr.messageHandler())
    clqStr.messageHandler()->setLogLevel(model->int_param[INT_PARAM_LOG_LEVEL]);
  clqStr.strengthenCliques(n, rows);
}

// Runs MILP-based bound propagation on model->solver_, in place. Mirrors
// Cbc_solveLPColdViaCbcSolver()'s approach (see that function's doc comment
// above for the rationale): builds a throwaway CbcSolver wrapping `solver`
// directly via assignSolver() (never a clone, and never owning it -- see
// setModelOwnsSolver(false) below), so that the bounds tightened here are
// the persistent ones in the C interface's own OsiClpSolverInterface, not a
// copy that would be discarded when the throwaway CbcSolver is destroyed.
//
// Deliberately calls CbcSolver::strengthenBounds() directly -- the same
// bound-propagation routine used internally by preRootLPStrenghtening() and
// by the `cbc` command line's standalone -doBoundPropagation action -- and
// not runBoundPropagation() (the CLI-action wrapper), since the latter
// additionally checks/reports on CbcSolver's own goodModel_ bookkeeping,
// which is never populated on this throwaway-CbcSolver path (goodModel_ is
// only set when CbcSolver itself reads/loads the model, e.g. via readMps()).
int CBC_LINKAGE
Cbc_propagateBounds(Cbc_Model *model)
{
  Cbc_flush(model);
  OsiClpSolverInterface *solver = model->solver_;

  CbcSolver cbcSolver;
  {
    OsiSolverInterface *tmp = solver;
    cbcSolver.model()->assignSolver(tmp, false);
  }
  cbcSolver.model()->setModelOwnsSolver(false);
  cbcSolver.initialize();
  cbcSolver.parameters().disableWelcomePrinting();
  cbcSolver.model()->messageHandler()->setLogLevel(model->int_param[INT_PARAM_LOG_LEVEL]);

  bool ok = cbcSolver.strengthenBounds(solver);
  return ok ? 0 : 1;
}

static void Cbc_cleanOptResults(Cbc_Model *model) {
  model->obj_value = COIN_DBL_MAX;
  model->mipStatus = -1;
  model->mipSecStatus = -1;
  model->mipIsAbandoned = 0;
  model->mipIsProvenOptimal = 0;
  model->mipIsProvenInfeasible = 0;
  model->mipIsContinuousUnbounded = 0;
  model->mipIsNodeLimitReached = 0;
  model->mipIsSecondsLimitReached = 0;
  model->mipIsSolutionLimitReached = 0;
  model->mipIsInitialSolveAbandoned = 0;
  model->mipIsInitialSolveProvenOptimal = 0;
  model->mipIsInitialSolveProvenPrimalInfeasible = 0;
  model->mipBestPossibleObjValue = COIN_DBL_MIN;
  model->mipNumSavedSolutions = 0;
  model->mipNodeCount = 0;
  model->mipIterationCount = 0;
  model->x = NULL;
  model->rActv = NULL;
  model->rSlk = NULL;
}

static void Cbc_getMIPOptimizationResults( Cbc_Model *model, CbcModel &cbcModel ) {
  model->mipStatus = cbcModel.status();
  model->mipSecStatus = cbcModel.secondaryStatus();
  model->mipIsAbandoned = cbcModel.isAbandoned();
  model->mipIsProvenOptimal = cbcModel.isProvenOptimal();
  model->mipIsProvenInfeasible = cbcModel.isProvenInfeasible();
  model->mipIsContinuousUnbounded = cbcModel.isContinuousUnbounded();
  model->mipIsNodeLimitReached = cbcModel.isNodeLimitReached();
  model->mipIsSecondsLimitReached = cbcModel.isSecondsLimitReached();
  model->mipIsSolutionLimitReached = cbcModel.isSolutionLimitReached();
  model->mipIsInitialSolveAbandoned = cbcModel.isInitialSolveAbandoned();
  model->mipIsInitialSolveProvenOptimal = cbcModel.isInitialSolveProvenOptimal();
  model->mipIsInitialSolveProvenPrimalInfeasible = cbcModel.isInitialSolveProvenPrimalInfeasible();
  model->mipIterationCount = cbcModel.getIterationCount();
  model->mipNodeCount = cbcModel.getNodeCount();
  model->mipNumSavedSolutions = cbcModel.numberSavedSolutions();
  model->mipBestPossibleObjValue = cbcModel.getBestPossibleObjValue();

  int numSols = model->mipNumSavedSolutions;

  if ( numSols == 0 )
    return;

  /* allocating space for MIP solution(s) related structures */
  if (model->mipBestSolution == NULL) {
    model->mipSavedSolution = new std::vector< std::vector< double > >();
    model->mipSavedSolutionObj = new std::vector< double >();
    model->mipBestSolution = new std::vector< double >();
    model->mipRowActivity = new std::vector< double >();
  }
  int numCols = Cbc_getNumCols(model);
  int numRows = Cbc_getNumRows(model);
  model->mipSavedSolution->resize( numSols );
  for ( int i=0 ; i<numSols ; ++i )
    (*(model->mipSavedSolution))[i].resize( numCols );

  model->mipSavedSolutionObj->resize( numSols );
  model->mipBestSolution->resize( numCols );
  model->mipRowActivity->resize( numRows );

  OsiClpSolverInterface *solver = model->solver_;
  if (model->int_param[INT_PARAM_ROUND_INT_VARS]) {
    cbcModel.roundIntVars();
  }

  memcpy( VEC_PTR(model->mipBestSolution), cbcModel.bestSolution(), sizeof(double)*numCols );
  model->x = VEC_PTR(model->mipBestSolution);
  model->obj_value = cbcModel.getObjValue();

  /* solution pool */
  for ( int i=0 ; i<numSols ; ++i ) {
    (*(model->mipSavedSolutionObj))[i] = cbcModel.savedSolutionObjective(i) * cbcModel.solver()->getObjSense();
    const double *xi = cbcModel.savedSolution(i);
    double *xd = model->mipSavedSolution->operator[](i).data();
    memcpy(xd, xi, sizeof(double)*numCols );
    if (model->int_param[INT_PARAM_ROUND_INT_VARS]) {
      for ( int j=0 ; (j<numCols) ; ++j ) {
        if ( cbcModel.isInteger(j) ) {
          xd[j] = floor(xd[j]+0.5);
        }
      }
    } /* round integer variables */
  } /* saving solution pool */

  /* cbcModel.getRowActivity() (== solver_->getRowActivity() of CbcModel's
     *internal* working solver) reflects whatever LP was last resolved
     during the search -- typically the node where B&B stopped, which is
     not necessarily the node that produced the incumbent. Trusting it here
     silently hands back activity/slack values for the wrong point (e.g. a
     fractional sibling node), rather than for cbcModel.bestSolution(). The
     original problem's row activity at the incumbent must instead be
     recomputed directly as A * bestSolution against the untouched
     model->solver_ matrix. */
  model->mipRowActivity->assign(numRows, 0.0);
  model->solver_->getMatrixByCol()->times(cbcModel.bestSolution(), VEC_PTR(model->mipRowActivity));
  Cbc_updateSlack(model, VEC_PTR(model->mipRowActivity));
  model->rSlk = model->slack->data();
  model->rActv = model->mipRowActivity->data();

  if (cbcModel.getObjSense()==-1) {
    model->obj_value = 0.0;

    for (int j=0 ; j<solver->getNumCols() ; ++j )
      model->obj_value += cbcModel.bestSolution()[j] * solver->getObjCoefficients()[j];
  } // circunvent CBC bug

  /* setting this solution as a MIPStart for possible next optimization */
  if (model->nColsMS) {
    if (model->colNamesMS) {
      free(model->colNamesMS[0]);
      free(model->colNamesMS);
      model->colNamesMS = NULL;
    }
    free(model->colValuesMS);
    model->colValuesMS = NULL;
  }

  /* Every nonzero, not every positive one: a start is a sparse statement of a
     point, so dropping the negative entries does not shrink it, it changes which
     point it describes. On a model with negative-valued integers the carried
     start used to arrive with those columns missing, and since the reader takes
     unmentioned columns to be zero, CbcMipStart would go on to complete a
     different -- and generally worse, or unbuildable -- solution than the one
     just found. */
  std::vector< std::string > cnames;
  std::vector< double > cvalues;
  model->charSpaceMS = 0;
  for ( int j=0 ; (j<cbcModel.getNumCols()) ; ++j ) {
    if ( fabs(cbcModel.bestSolution()[j]) >= 1e-8 ) {
      cnames.push_back( model->solver_->getColName(j) );
      cvalues.push_back( cbcModel.bestSolution()[j] );
      model->charSpaceMS += model->solver_->getColName(j).length() + 1;
    }
  }
  model->charSpaceMS *= sizeof(char);

  /* An all-zero solution leaves nothing to carry. Allocating for it would mean
     writing colNamesMS[0] into a zero-byte block, and the nColsMS==0 that
     follows would then stop the next solve from ever freeing either block. */
  if ( cnames.empty() ) {
    model->nColsMS = 0;
    model->colNamesMS = NULL;
    model->colValuesMS = NULL;
    model->charSpaceMS = 0;
    return;
  }

  model->colNamesMS = (char**)xmalloc(sizeof(char*)*cnames.size());
  model->colNamesMS[0] = (char*)xmalloc(sizeof(char)*model->charSpaceMS);
  model->nColsMS = cnames.size();
  for ( int i=1 ; (i<model->nColsMS) ; ++i )
    model->colNamesMS[i] = model->colNamesMS[i-1] + cnames[i-1].length() + 1;

  for ( int i=0 ; (i<model->nColsMS) ; ++i ) {
    strcpy(model->colNamesMS[i], cnames[i].c_str());
  }
  model->colValuesMS = (double*)xmalloc(sizeof(double)*model->nColsMS);
  memcpy(model->colValuesMS, cvalues.data(), sizeof(double)*model->nColsMS);
}

static int Cbc_configureStandalone(Cbc_Model *model, CbcSolver &solver)
{
  solver.initialize();
  solver.parameters().disableWelcomePrinting();
  solver.model()->setRandomSeed(model->int_param[INT_PARAM_RANDOM_SEED]);
  solver.model()->setUseElapsedTime(model->int_param[INT_PARAM_ELAPSED_TIME] == 1);
  solver.model()->setRoundIntegerVariables(model->int_param[INT_PARAM_ROUND_INT_VARS]);
  std::deque< std::string > queue;
  queue.push_back("-log=" + std::to_string(model->int_param[INT_PARAM_LOG_LEVEL]));
  if (model->randomSeedSet)
    queue.push_back("-randomCbcSeed=" + std::to_string(model->int_param[INT_PARAM_RANDOM_SEED]));
  {
    char tolerance[64];
    snprintf(tolerance, sizeof(tolerance), "%.17g", model->dbl_param[DBL_PARAM_INT_TOL]);
    queue.push_back(std::string("-integerTolerance=") + tolerance);
  }
  char value[64];
  if (model->dbl_param[DBL_PARAM_TIME_LIMIT] != COIN_DBL_MAX) {
    snprintf(value, sizeof(value), "%.17g", model->dbl_param[DBL_PARAM_TIME_LIMIT]);
    queue.push_back(std::string("-seconds=") + value);
  }
  if (model->dbl_param[DBL_PARAM_CUTOFF] != COIN_DBL_MAX) {
    snprintf(value, sizeof(value), "%.17g", model->dbl_param[DBL_PARAM_CUTOFF]);
    queue.push_back(std::string("-cutoff=") + value);
  }
#ifdef CBC_THREAD
  queue.push_back("-threads=" + std::to_string(model->int_param[INT_PARAM_THREADS]));
#endif
  for (const std::string &name : model->vcbcOptions) {
    std::string field = name;
    const size_t start = field.find_first_not_of('-');
    if (start == std::string::npos)
      continue;
    field.erase(0, start);
    if (Cbc_isAction(field)) {
      fprintf(stderr, "Standalone configuration ignores action '%s'\n", field.c_str());
      continue;
    }
    queue.push_back("-" + field + "=" + model->cbcOptions[name]);
  }
  const char *optionsFile = getenv("COIN_CBC_OPTIONS");
  if (optionsFile) {
    FILE *fp = fopen(optionsFile, "r");
    if (!fp) {
      fprintf(stderr, "Unable to open COIN_CBC_OPTIONS file %s\n", optionsFile);
      return -1;
    }
    char line[512];
    bool valid = true;
    while (fgets(line, sizeof(line), fp)) {
      if (line[0] == '*')
        continue;
      std::istringstream input(line);
      std::string field;
      while (input >> field) {
        const size_t start = field.find_first_not_of('-');
        if (start == std::string::npos) {
          valid = false;
          break;
        }
        field.erase(0, start);
        const size_t equal = field.find('=');
        const std::string name = field.substr(0, equal);
        if (Cbc_isAction(name)) {
          fprintf(stderr, "Standalone configuration ignores action '%s'\n", name.c_str());
          if (equal == std::string::npos && Cbc_actionTakesFile(name)) {
            input >> std::ws;
            if (input.peek() != '-' && input.peek() != std::char_traits< char >::eof()) {
              std::string ignored;
              input >> ignored;
            }
          }
          continue;
        }
        if (equal == std::string::npos) {
          std::string value;
          if (!(input >> value)) {
            fprintf(stderr, "Missing value for standalone option '%s'\n", name.c_str());
            valid = false;
            break;
          }
          field += "=" + value;
        }
        queue.push_back("-" + field);
      }
      if (!valid)
        break;
    }
    if (ferror(fp)) {
      fprintf(stderr, "Error reading COIN_CBC_OPTIONS file %s\n", optionsFile);
      valid = false;
    }
    fclose(fp);
    if (!valid)
      return -1;
  }
  queue.push_back("-quit");
  return solver.run(queue);
}

class CbcRowTrackingSolver : public OsiClpSolverInterface {
public:
  explicit CbcRowTrackingSolver(const OsiClpSolverInterface &solver)
    : OsiClpSolverInterface(solver)
  {
    for (int i = 0; i < getNumRows(); ++i)
      rowMap_.push_back(i);
  }

  OsiSolverInterface *clone(bool copyData = true) const override
  {
    if (copyData)
      return new CbcRowTrackingSolver(*this);
    OsiClpSolverInterface empty;
    return new CbcRowTrackingSolver(empty);
  }

  void deleteRows(const int count, const int *indices) override
  {
    if (count <= 0) {
      OsiClpSolverInterface::deleteRows(count, indices);
      return;
    }
    std::vector< int > removed(indices, indices + count);
    std::sort(removed.begin(), removed.end());
    for (size_t i = 0; i < rowMap_.size(); ++i) {
      int &row = rowMap_[i];
      if (row < 0)
        continue;
      std::vector< int >::const_iterator pos = std::lower_bound(removed.begin(), removed.end(), row);
      if (pos != removed.end() && *pos == row)
        row = -1;
      else
        row -= static_cast< int >(pos - removed.begin());
    }
    OsiClpSolverInterface::deleteRows(count, indices);
  }

  const std::vector< int > &rowMap() const { return rowMap_; }

private:
  std::vector< int > rowMap_;
};

static int Cbc_strengthenModelImpl(Cbc_Model *model, int *rowMap, int rowMapSize)
{
  Cbc_flush(model);
  const int originalRows = model->solver_->getNumRows();
  if (rowMap && rowMapSize < originalRows) {
    fprintf(stderr, "Cbc_strengthenModelWithRowMapping: row map is too small\n");
    return -1;
  }
  model->standaloneProgressHistory.reset();
  std::unique_ptr< CbcRowTrackingSolver > tracked;
  if (rowMap)
    tracked.reset(new CbcRowTrackingSolver(*model->solver_));
  const OsiClpSolverInterface &source = tracked
    ? static_cast< const OsiClpSolverInterface & >(*tracked) : *model->solver_;
  CbcSolver solver(source);
  if (Cbc_configureStandalone(model, solver))
    return -1;
  if (model->progress_info_callback)
    CbcStandaloneProgressAccess::prepare(*solver.model());
  const int result = solver.strengthenModel();
  if (result < 0)
    return result;
  if (model->progress_info_callback
    || !solver.parameters()[CbcParam::PROGRESSCSVFILE]->fileName().empty())
    model->standaloneProgressHistory.reset(
      new CbcStandaloneProgressHistory(CbcStandaloneProgressAccess::history(*solver.model())));
  OsiClpSolverInterface *strengthened = dynamic_cast< OsiClpSolverInterface * >(solver.model()->solver());
  if (!strengthened) {
    fprintf(stderr, "Cbc_strengthenModel: expected an OsiClp solver\n");
    return -1;
  }
  if (rowMap) {
    const CbcRowTrackingSolver *tracking = dynamic_cast< const CbcRowTrackingSolver * >(strengthened);
    if (!tracking || tracking->rowMap().size() != static_cast< size_t >(originalRows)) {
      fprintf(stderr, "Cbc_strengthenModelWithRowMapping: row tracking was lost\n");
      return -1;
    }
    std::copy(tracking->rowMap().begin(), tracking->rowMap().end(), rowMap);
  }
  *model->solver_ = *strengthened;
  fillAllNameIndexes(model);
  model->lastOptimization = ModelNotOptimized;
  Cbc_cleanOptResults(model);
  if (model->mipBestSolution) {
    delete model->mipSavedSolution;
    delete model->mipSavedSolutionObj;
    delete model->mipBestSolution;
    delete model->mipRowActivity;
    model->mipSavedSolution = NULL;
    model->mipSavedSolutionObj = NULL;
    model->mipBestSolution = NULL;
    model->mipRowActivity = NULL;
  }
  return result;
}

int CBC_LINKAGE
Cbc_strengthenModel(Cbc_Model *model)
{
  try {
    return Cbc_strengthenModelImpl(model, NULL, 0);
  } catch (const CoinError &error) {
    fprintf(stderr, "Cbc_strengthenModel: %s::%s: %s\n",
      error.className().c_str(), error.methodName().c_str(), error.message().c_str());
  } catch (const std::exception &error) {
    fprintf(stderr, "Cbc_strengthenModel: %s\n", error.what());
  }
  return -1;
}

int CBC_LINKAGE
Cbc_strengthenModelWithRowMapping(Cbc_Model *model, int *rowMap, int rowMapSize)
{
  if (!rowMap) {
    fprintf(stderr, "Cbc_strengthenModelWithRowMapping: null row map\n");
    return -1;
  }
  try {
    return Cbc_strengthenModelImpl(model, rowMap, rowMapSize);
  } catch (const CoinError &error) {
    fprintf(stderr, "Cbc_strengthenModelWithRowMapping: %s::%s: %s\n",
      error.className().c_str(), error.methodName().c_str(), error.message().c_str());
  } catch (const std::exception &error) {
    fprintf(stderr, "Cbc_strengthenModelWithRowMapping: %s\n", error.what());
  }
  return -1;
}

static int Cbc_runSppGraspImpl(Cbc_Model *model)
{
  Cbc_flush(model);
  if (model->nSos || model->solver_->numberSOS() || model->lazyConstrs
    || model->cutCBAtSol) {
    fprintf(stderr, "Cbc_runSppGrasp: SOS and lazy constraints are not supported\n");
    return -1;
  }
  CbcSolver solver(*model->solver_);
  if (Cbc_configureStandalone(model, solver))
    return -1;
  Cbc_addMS(model, *solver.model());
  if (model->standaloneProgressHistory && model->standaloneProgressHistory->preparation)
    CbcStandaloneProgressAccess::restore(*solver.model(), *model->standaloneProgressHistory);
  model->standaloneProgressHistory.reset();
  if (model->progress_info_callback) {
    Cbc_EventHandler handler(solver.model());
    handler.info_callback = model->progress_info_callback;
    handler.infoData = model->progressInfoData;
    handler.cModel = model;
#ifdef CBC_THREAD
    handler.cbcMutex = &model->cbcMutexEvent;
#endif
    solver.model()->passInEventHandler(&handler);
  }
  const bool hadPrevious = model->lastOptimization == IntegerOptimization
    && model->mipNumSavedSolutions > 0 && model->mipBestSolution;
  bool retainedPrevious = false;
  if (hadPrevious && model->mipBestSolution->size() == static_cast< size_t >(Cbc_getNumCols(model))) {
    double rowViolation, colViolation;
    int rowIndex, colIndex;
    const double *previous = model->mipBestSolution->data();
    bool finite = true;
    for (int j = 0; j < Cbc_getNumCols(model); ++j)
      finite = finite && std::isfinite(previous[j]);
    if (finite && Cbc_checkFeasibility(model, previous, &rowViolation, &rowIndex,
          &colViolation, &colIndex)) {
      double offset = 0.0, objective = 0.0;
      model->solver_->getDblParam(OsiObjOffset, offset);
      objective = -offset;
      for (int j = 0; j < Cbc_getNumCols(model); ++j)
        objective += model->solver_->getObjCoefficients()[j] * previous[j];
      objective *= model->solver_->getObjSense();
      if (std::isfinite(objective)) {
        solver.model()->setBestSolution(previous, Cbc_getNumCols(model), objective, false);
        retainedPrevious = true;
      }
    }
  }
  if (hadPrevious && !retainedPrevious) {
    if (model->iniSol && *model->iniSol == *model->mipBestSolution) {
      delete model->iniSol;
      model->iniSol = NULL;
    }
    Cbc_cleanOptResults(model);
    model->mipStatus = 1;
  }
  if (model->iniSol && model->iniSol->size() == static_cast< size_t >(Cbc_getNumCols(model))) {
    const double *initial = model->iniSol->data();
    double rowViolation, colViolation;
    int rowIndex, colIndex;
    bool finite = true;
    for (int j = 0; j < Cbc_getNumCols(model); ++j)
      finite = finite && std::isfinite(initial[j]);
    if (finite && Cbc_checkFeasibility(model, initial, &rowViolation, &rowIndex,
          &colViolation, &colIndex)) {
      double offset = 0.0, objective = 0.0;
      model->solver_->getDblParam(OsiObjOffset, offset);
      objective = -offset;
      for (int j = 0; j < Cbc_getNumCols(model); ++j)
        objective += model->solver_->getObjCoefficients()[j] * initial[j];
      objective *= model->solver_->getObjSense();
      if (std::isfinite(objective)
        && (!solver.model()->bestSolution()
          || objective < solver.model()->getMinimizationObjValue() - 1.0e-7))
        solver.model()->setBestSolution(initial, Cbc_getNumCols(model), objective, false);
    } else {
      fprintf(stderr, "Cbc_runSppGrasp: initial solution is infeasible; preserving it for solve\n");
    }
  }
  std::vector< std::string > originalNames;
  std::vector< double > originalValues;
  for (int i = 0; i < model->nColsMS; ++i) {
    originalNames.push_back(model->colNamesMS[i]);
    originalValues.push_back(model->colValuesMS[i]);
  }
  const int result = solver.runSppGrasp();
  if (result < 0)
    return result;
  model->standaloneSppPending = true;
  if (model->progress_info_callback
    || !solver.parameters()[CbcParam::PROGRESSCSVFILE]->fileName().empty())
    model->standaloneProgressHistory.reset(
      new CbcStandaloneProgressHistory(CbcStandaloneProgressAccess::history(*solver.model())));
  Cbc_cleanOptResults(model);
  model->lastOptimization = IntegerOptimization;
  if (solver.model()->bestSolution()) {
    Cbc_getMIPOptimizationResults(model, *solver.model());
    if (!originalNames.empty()) {
      std::vector< const char * > names;
      for (const std::string &name : originalNames)
        names.push_back(name.c_str());
      Cbc_setMIPStart(model, static_cast< int >(names.size()), names.data(), originalValues.data());
    }
    model->mipIsInitialSolveAbandoned = 0;
    model->mipIsInitialSolveProvenOptimal = 0;
    model->mipIsInitialSolveProvenPrimalInfeasible = 0;
    double offset = 0.0;
    model->solver_->getDblParam(OsiObjOffset, offset);
    model->obj_value = -offset;
    for (int j = 0; j < Cbc_getNumCols(model); ++j)
      model->obj_value += model->solver_->getObjCoefficients()[j] * solver.model()->bestSolution()[j];
    Cbc_setInitialSolution(model, solver.model()->bestSolution());
  }
  model->mipStatus = 1;
  model->mipSecStatus = solver.model()->secondaryStatus() == 5 ? 5 : -1;
  return result;
}

int CBC_LINKAGE
Cbc_runSppGrasp(Cbc_Model *model)
{
  try {
    return Cbc_runSppGraspImpl(model);
  } catch (const CoinError &error) {
    fprintf(stderr, "Cbc_runSppGrasp: %s::%s: %s\n",
      error.className().c_str(), error.methodName().c_str(), error.message().c_str());
  } catch (const std::exception &error) {
    fprintf(stderr, "Cbc_runSppGrasp: %s\n", error.what());
  }
  return -1;
}

int CBC_LINKAGE
Cbc_solve(Cbc_Model *model)
{
  Cbc_cleanOptResults(model);

  /* Push any buffered rows/columns onto the solver before anything reads it.
   * Cbc_addCol()/Cbc_addRow() only append to model->cXxx/rXxx staging arrays;
   * nothing reaches solver_ until Cbc_flush(). Until commit 609c9c48 this
   * function opened with an unconditional Cbc_solveLinearProgram(), which
   * flushes as its first act, so the flush was incidental rather than
   * explicit -- and removing that call left Cbc_solve() reading an empty
   * solver_. The consequences were both silent and severe: the dispatch test
   * just below asks solver_->getNumIntegers(), which is 0 for a
   * freshly-built model however many integers were declared, so every
   * pure-C-interface MIP was routed to the LP branch and Cbc_solve()
   * returned the *relaxation* bound while reporting isProvenOptimal(); and
   * the CbcModel built further down was copied from a solver_ still missing
   * every row and column buffered since the last flush, so a constraint
   * added after an earlier solve was simply dropped from the model it was
   * meant to constrain. Either way the answer is wrong, with no diagnostic.
   *
   * Note this cannot be left to Cbc_solveLinearProgram() as before: with the
   * flush deferred, the test that decides whether to *call* it is itself
   * reading the stale solver. */
  Cbc_flush(model);

  /* Caller explicitly asked to solve only the LP relaxation
   * (Cbc_setSolveRelax), OR the model has no integer/SOS entities at all
   * (it's really just an LP): dispatch to Cbc_solveLinearProgram() and
   * skip building a CbcModel/CbcSolver entirely -- no point going through
   * the B&B machinery just to stop at the root, and doing so for the
   * degenerate 0-integer/SOS case currently mis-reports
   * isProvenInfeasible() (next-branch regression from commit 609c9c48). */
  if (model->relax_ == 1 ||
      (model->solver_->getNumIntegers() + model->nSos) == 0) {
    int res = Cbc_solveLinearProgram(model);

    if (res < 0)
      return 2; // abandoned: nothing loaded, or the LP settings were rejected
    if (res == 1)
      return 1;
    if (res == 2 || res == 3)
      return 0;

    OsiClpSolverInterface *solver = model->solver_;
    if (solver->isProvenOptimal() || solver->isIterationLimitReached()) {
      model->obj_value = solver->getObjValue();
      Cbc_updateSlack(model, solver->getRowActivity());
      model->x = solver->getColSolution();
      model->rSlk = model->slack->data();
      model->rActv = solver->getRowActivity();
    }
    return 0;
  }

  model->lastOptimization = IntegerOptimization;
  OsiClpSolverInterface *solver = model->solver_;
  OsiClpSolverInterface linearProgram(*solver);
  CbcModel cbcModel(linearProgram);
  try {
    /* stored lazy Constraints */
    if (model->lazyConstrs) {
      cbcModel.addCutGenerator(model->lazyConstrs, 1, "Stored LazyConstraints", true, 1);
      model->cutCBAtSol = 1;
    }

    Cbc_EventHandler *cbc_eh = NULL;
    if (model->inc_callback!=NULL || model->progress_info_callback!=NULL)
    {
      cbc_eh = new Cbc_EventHandler(&cbcModel);
#ifdef CBC_THREAD
      cbc_eh->cbcMutex = &(model->cbcMutexEvent);
#endif

      if (model->inc_callback) {
        cbc_eh->inc_callback = model->inc_callback;
        cbc_eh->appData = model->icAppData;
      }
      cbc_eh->cModel = model;
      cbc_eh->info_callback = model->progress_info_callback;
      cbc_eh->infoData = model->progressInfoData;

      cbcModel.passInEventHandler(cbc_eh);
    } // callbacks

    /* initial solution */
    if (model->iniSol)
      cbcModel.setBestSolution(model->iniSol->data(), Cbc_getNumCols(model), model->iniObj, true);

    // add cut generator if necessary
    if (model->cut_callback) {
      cbcModel.setKeepNamesPreproc(true);

      CglCallback cglCb;
      cglCb.appdata = model->cutCBData;
      cglCb.cut_callback_ = model->cut_callback;
#ifdef CBC_THREAD
      cglCb.cbcMutex = &(model->cbcMutexCG);
#endif
      cbcModel.addCutGenerator( &cglCb, model->cutCBhowOften, model->cutCBName.c_str(), true, model->cutCBAtSol );
    }

    if (model->cutCBAtSol) {
      /* lazy constraints require no pre-processing and no heuristics */
      Cbc_setParameter(model, "preprocess", "off");
      Cbc_setParameter(model, "heur", "off");
      Cbc_setParameter(model, "cgraph", "off");
      Cbc_setParameter(model, "clqstr", "off");
    } else {
      switch (model->int_param[INT_PARAM_CGRAPH]) {
        case 0:
          Cbc_setParameter(model, "cgraph", "off");
          break;
        case 2:
          Cbc_setParameter(model, "cgraph", "on");
          break;
        case 3:
          Cbc_setParameter(model, "cgraph", "clq");
          break;
      }
    }

    switch (model->int_param[INT_PARAM_CLIQUE_MERGING]) {
      case 0:
        Cbc_setParameter(model, "clqstr", "off");
        break;
      case 2:
        Cbc_setParameter(model, "clqstr", "before");
        break;
      case 3:
        Cbc_setParameter(model, "clqstr", "after");
        break;
    }

    Cbc_MessageHandler *cbcmh  = NULL;

    if (model->userCallBack) {
      cbcmh = new Cbc_MessageHandler( model );
      cbcmh->setCallBack(model->userCallBack);
      cbcmh->setModel(model);
      cbcModel.passInMessageHandler(cbcmh);
    }

    // --- Use CbcSolver for parameter handling and solve ---
    CbcSolver cbcSolver(cbcModel);
    cbcSolver.initialize();
    cbcSolver.parameters().disableWelcomePrinting();
    if (model->standaloneSppPending) {
      cbcSolver.noteStandaloneSppGrasp();
      model->standaloneSppPending = false;
    }

    // adds SOSs if any
    Cbc_addAllSOS(model, *cbcSolver.model());

    // adds MIPStart if any
    Cbc_addMS(model, *cbcSolver.model());

    // Build command queue from string parameters set via Cbc_setParam/Cbc_setParameter
    std::deque< std::string > inputQueue;
    for ( size_t i=0 ; i<model->vcbcOptions.size() ; ++i ) {
      std::string param = model->vcbcOptions[i];
      std::string val = model->cbcOptions[param];
      if (val.size()) {
        std::stringstream ss;
        ss << "-" << param << "=" << val;
        inputQueue.push_back(ss.str().c_str());
      } else {
        std::stringstream ss;
        ss << "-" << param;
        inputQueue.push_back(ss.str());
      }
    }
    // add in from options file
    if (getenv("COIN_CBC_OPTIONS")) {
FILE * fp =fopen(getenv("COIN_CBC_OPTIONS"),"r");
if (fp) {
  char line[512];
  int logLevel = Cbc_getLogLevel(model);
  if (logLevel)
    printf("Adding options from file %s\n",getenv("COIN_CBC_OPTIONS"));
  while (fgets(line, 200, fp)) {
    if (line[0]=='*')
      continue;
    int nchar = strlen(line);
    if (nchar<2)
      continue;
    if (line[0]!='-') {
      memmove(line+1,line,nchar+1);
      nchar++;
      line[0]='-';
    }
    char *pos=line;
    char *put=line;
    while (true) {
      while (*pos != '\n' && *pos != '\0'
       && *pos != ' ' && *pos != '\t')
  pos++;
      char save = *pos;
      *pos = '\0';
      if (strlen(put)) {
  inputQueue.push_back(put);
  if (logLevel)
    std::cout << put << " ";
      }
      if (save == ' ' || save == '\t') {
  pos++;
  while (*pos == ' ' || *pos == '\t')
    pos++;
  put = pos;
      } else {
  break;
      }
    }
  }
  if (logLevel)
    std::cout << std::endl;
  fclose(fp);
} else {
  fprintf(stderr, "Unable to open COIN_CBC_OPTIONS file %s\n",
    getenv("COIN_CBC_OPTIONS"));
  fflush(stderr);
}
    }

    // Translate typed C interface parameters to command-queue strings.
    // This replaces the manual cbcModel.setXxx() + parameters.setParamVal() boilerplate.
    // They go in front of the queue so that parameters set by name and
    // COIN_CBC_OPTIONS override them.
    {
      std::deque< std::string > typedQueue;
      auto addParam = [&](const char *n, double v) {
        char buf[64]; snprintf(buf, sizeof(buf), "%g", v);
        std::string s = std::string("-") + n + "=" + buf;
        typedQueue.push_back(s);
      };
      auto addParamI = [&](const char *n, int v) {
        char buf[32]; snprintf(buf, sizeof(buf), "%d", v);
        std::string s = std::string("-") + n + "=" + buf;
        typedQueue.push_back(s);
      };

      if (model->dbl_param[DBL_PARAM_TIME_LIMIT] != COIN_DBL_MAX)
        addParam("sec", model->dbl_param[DBL_PARAM_TIME_LIMIT]);
      if (model->int_param[INT_PARAM_MAX_NODES] != INT_MAX)
        addParamI("maxN", model->int_param[INT_PARAM_MAX_NODES]);
      if (model->int_param[INT_PARAM_MAX_SOLS] != INT_MAX)
        addParamI("maxSo", model->int_param[INT_PARAM_MAX_SOLS]);
      if (model->dbl_param[DBL_PARAM_CUTOFF] != COIN_DBL_MAX)
        addParam("cutoff", model->dbl_param[DBL_PARAM_CUTOFF]);
      addParam("allow", model->dbl_param[DBL_PARAM_ALLOWABLE_GAP]);
      addParam("ratio", model->dbl_param[DBL_PARAM_GAP_RATIO]);
      addParam("integerT", model->dbl_param[DBL_PARAM_INT_TOL]);
      addParamI("log", model->int_param[INT_PARAM_LOG_LEVEL]);
      addParamI("strong", model->int_param[INT_PARAM_STRONG_BRANCHING]);
      addParamI("trust", model->int_param[INT_PARAM_NUMBER_BEFORE]);
      if (model->int_param[INT_PARAM_CUT_PASS] != -1)
        addParamI("passC", model->int_param[INT_PARAM_CUT_PASS]);
      if (model->int_param[INT_PARAM_CUT_PASS_IN_TREE] != 1)
        addParamI("passt", model->int_param[INT_PARAM_CUT_PASS_IN_TREE]);
      if (model->int_param[INT_PARAM_FPUMP_ITS] != 30)
        addParamI("passF", model->int_param[INT_PARAM_FPUMP_ITS]);
      addParamI("maxSaved", model->int_param[INT_PARAM_MAX_SAVED_SOLS]);
      addParamI("multiple", model->int_param[INT_PARAM_MULTIPLE_ROOTS]);
#ifdef CBC_THREAD
      if (model->int_param[INT_PARAM_THREADS] >= 1)
        addParamI("threads", model->int_param[INT_PARAM_THREADS]);
#endif
      if (model->dbl_param[DBL_PARAM_MAX_SECS_NOT_IMPROV_FS] != COIN_DBL_MAX)
        addParam("maxSecondsBest", model->dbl_param[DBL_PARAM_MAX_SECS_NOT_IMPROV_FS]);
      if (model->int_param[INT_PARAM_MAX_NODES_NOT_IMPROV_FS] != INT_MAX)
        addParamI("maxNodesBest", model->int_param[INT_PARAM_MAX_NODES_NOT_IMPROV_FS]);
      if (model->int_param[INT_PARAM_MIPSTART_FIX]) {
        static const char *const mipStartFixKwd[] = { "integerZero", "integer", "all" };
        int m = model->int_param[INT_PARAM_MIPSTART_FIX];
        if (m < 0 || m > 2)
          m = 0;
        typedQueue.push_back(std::string("-mipStartFix=") + mipStartFixKwd[m]);
      }
      inputQueue.insert(inputQueue.begin(), typedQueue.begin(), typedQueue.end());
    }

    // LP progress was already printed by Cbc_solveLinearProgram(); suppress it
    inputQueue.push_back("-lpIterFreq=0");
    inputQueue.push_back("-lpTimeFreq=0");
    inputQueue.push_back("-solve");
    inputQueue.push_back("-quit");

    OsiBabSolver defaultC;
    if (model->cutCBAtSol) {
      defaultC.setSolverType(4);
      cbcSolver.model()->solver()->setAuxiliaryInfo(&defaultC);
      cbcSolver.model()->passInSolverCharacteristics(&defaultC);
    }

    if (!model->problemSummaryPrinted) {
      CbcOutput::printProblemSummary(cbcSolver.model()->messageHandler(),
        *cbcSolver.model()->solver(), model->int_param[INT_PARAM_LOG_LEVEL]);
    }
    model->problemSummaryPrinted = 0;

    cbcSolver.model()->setRoundIntegerVariables( model->int_param[INT_PARAM_ROUND_INT_VARS] );
    cbcSolver.model()->setRandomSeed(model->int_param[INT_PARAM_RANDOM_SEED]);
    cbcSolver.model()->setUseElapsedTime( (model->int_param[INT_PARAM_ELAPSED_TIME] == 1) );
    if (model->standaloneProgressHistory
      && (model->nSos || model->solver_->numberSOS() || model->lazyConstrs || model->cutCBAtSol)) {
      cbcSolver.model()->messageHandler()->message(CBC_GENERAL, cbcSolver.model()->messages())
        << "Standalone progress history discarded: model constraints changed" << CoinMessageEol;
      model->standaloneProgressHistory.reset();
    }
    if (model->standaloneProgressHistory)
      CbcStandaloneProgressAccess::restore(*cbcSolver.model(), *model->standaloneProgressHistory);
    model->standaloneProgressHistory.reset();

    cbcSolver.run(inputQueue, cbc_callb);

    Cbc_getMIPOptimizationResults( model, *cbcSolver.model() );

    if (cbc_eh)
      delete cbc_eh;

    if (cbcmh)
      delete cbcmh;
  } catch (CoinError &e) {
    fprintf( stderr, "%s ERROR: %s::%s, %s\n", "Cbc_solve",
      e.className().c_str(), e.methodName().c_str(), e.message().c_str());
    fflush(stderr);
    abort();
  }

  return model->mipStatus;
}

void CBC_LINKAGE Cbc_addIncCallback(
    Cbc_Model *model, cbc_incumbent_callback inccb,
    void *appData )
{
  model->inc_callback = inccb;
  model->icAppData = appData;
}

void CBC_LINKAGE Cbc_setProgressCallback(
  Cbc_Model *model, cbc_progress_info_callback cb, void *appData)
{
  model->progress_info_callback = cb;
  model->progressInfoData = appData;
}

void CBC_LINKAGE Cbc_addCutCallback(
    Cbc_Model *model,
    cbc_cut_callback cutcb,
    const char *name,
    void *appData,
    int howOften,
    char atSolution )
{
  model->cut_callback = cutcb;
  model->cutCBName = std::string(name);
  model->cutCBData = appData;
  model->cutCBhowOften = howOften;
  model->cutCBAtSol = atSolution;
}

int CBC_LINKAGE
Cbc_getNumCols(Cbc_Model *model)
{
  return model->solver_->getNumCols() + model->nCols;
}

int CBC_LINKAGE
Cbc_getNumRows(Cbc_Model *model)
{
  return model->solver_->getNumRows() + model->nRows;
}


int CBC_LINKAGE
Cbc_getIterationCount(Cbc_Model *model) {
  return model->mipIterationCount;
}

/** Number of non-zero entries in a row */
int CBC_LINKAGE
Cbc_getRowNz(Cbc_Model *model, int row)
{
  VALIDATE_ROW_INDEX( row, model);
  Cbc_flush(model);

  const CoinPackedMatrix *cpmRow = model->solver_->getMatrixByRow();
  return cpmRow->getVectorLengths()[row];
}

/** Indices of variables that appear on this row */
const int *CBC_LINKAGE
Cbc_getRowIndices(Cbc_Model *model, int row)
{
  VALIDATE_ROW_INDEX( row, model);
  Cbc_flush(model);

  const CoinPackedMatrix *cpmRow = model->solver_->getMatrixByRow();
  const CoinBigIndex *starts = cpmRow->getVectorStarts();
  const int *ridx = cpmRow->getIndices() + starts[row];
  return ridx;
}

/** Coefficients of variables that appear on this row */
const double *CBC_LINKAGE
Cbc_getRowCoeffs(Cbc_Model *model, int row)
{
  VALIDATE_ROW_INDEX( row, model);
  Cbc_flush(model);

  const CoinPackedMatrix *cpmRow = model->solver_->getMatrixByRow();
  const CoinBigIndex *starts = cpmRow->getVectorStarts();
  const double *rcoef = cpmRow->getElements() + starts[row];
  return rcoef;
}

/** Number of non-zero entries in a column */
int CBC_LINKAGE
Cbc_getColNz(Cbc_Model *model, int col)
{
  VALIDATE_COL_INDEX( col, model );
  Cbc_flush(model);

  const CoinPackedMatrix *cpmCol = model->solver_->getMatrixByCol();
  return cpmCol->getVectorLengths()[col];
}

/** Indices of rows that a column appears */
const int *CBC_LINKAGE
Cbc_getColIndices(Cbc_Model *model, int col)
{
  VALIDATE_COL_INDEX( col, model );
  Cbc_flush(model);

  const CoinPackedMatrix *cpmCol = model->solver_->getMatrixByCol();
  const CoinBigIndex *starts = cpmCol->getVectorStarts();
  const int *cidx = cpmCol->getIndices() + starts[col];
  return cidx;
}

/** Coefficients that a column appear in rows */
const double *CBC_LINKAGE
Cbc_getColCoeffs(Cbc_Model *model, int col)
{
  VALIDATE_COL_INDEX( col, model );
  Cbc_flush(model);

  const CoinPackedMatrix *cpmCol = model->solver_->getMatrixByCol();
  const CoinBigIndex *starts = cpmCol->getVectorStarts();
  const double *ccoef = cpmCol->getElements() + starts[col];
  return ccoef;
}

/** Right hand side of a row */
double CBC_LINKAGE
Cbc_getRowRHS(Cbc_Model *model, int row)
{
  VALIDATE_ROW_INDEX( row, model );

  if (row<model->solver_->getNumRows()) {
    return model->solver_->getRightHandSide()[row];
  } else {
    int idxRowBuffer = row - model->solver_->getNumRows();
    if (model->rUB[idxRowBuffer] < COIN_DBL_MAX)
      return model->rUB[idxRowBuffer];
    else
      return model->rLB[idxRowBuffer];
  }
}

/** Sense a row */
char CBC_LINKAGE
Cbc_getRowSense(Cbc_Model *model, int row)
{
  VALIDATE_ROW_INDEX( row, model );

  if (row<model->solver_->getNumRows()) {
    return model->solver_->getRowSense()[row];
  } else {
    int idxRowBuffer = row - model->solver_->getNumRows();
    if (fabs(model->rLB[idxRowBuffer]-model->rUB[idxRowBuffer]) <= 1e-15)
      return 'E';
    if (model->rUB[idxRowBuffer] == COIN_DBL_MAX)
      return 'G';
    if (model->rLB[idxRowBuffer] == -COIN_DBL_MAX)
      return 'L';

    return 'R';
  }
}

/** Are there a numerical difficulties? */
int CBC_LINKAGE
Cbc_isAbandoned(Cbc_Model *model)
{
  switch (model->lastOptimization) {
    case ModelNotOptimized:
      fprintf( stderr, "Information not available, model was not optimized yet.\n");
      abort();
      break;
    case ContinuousOptimization:
      return model->solver_->isAbandoned();
      break;
    case IntegerOptimization:
      return model->mipIsAbandoned;
  }

  return false;
}

/** Is optimality proven? */
int CBC_LINKAGE
Cbc_isProvenOptimal(Cbc_Model *model)
{
  switch (model->lastOptimization) {
    case ModelNotOptimized:
      fprintf( stderr, "Information not available, model was not optimized yet.\n");
      abort();
      break;
    case ContinuousOptimization:
      return model->solver_->isProvenOptimal();
    case IntegerOptimization:
      return model->mipIsProvenOptimal;
  }

  return false;
}

int CBC_LINKAGE
Cbc_isProvenInfeasible(Cbc_Model *model)
{
  switch (model->lastOptimization) {
    case ModelNotOptimized:
      fprintf( stderr, "Information not available, model was not optimized yet.\n");
      abort();
      break;
    case ContinuousOptimization:
      return model->solver_->isProvenPrimalInfeasible();
    case IntegerOptimization:
      if (model->mipStatus == -1)
        return model->solver_->isProvenPrimalInfeasible();
      return model->mipIsProvenInfeasible;
  }

  return false;
}

double CBC_LINKAGE
Cbc_getObjValue(Cbc_Model *model)
{
  return model->obj_value;
}

const double *CBC_LINKAGE
Cbc_getReducedCost(Cbc_Model *model)
{
  switch (model->lastOptimization) {
    case ModelNotOptimized:
      fprintf( stderr, "Information not available, model was not optimized yet.\n");
      abort();
      break;
    case ContinuousOptimization:
      return model->solver_->getReducedCost();
    case IntegerOptimization:
      fprintf( stderr, "Information only available when optimizing continuous models.\n");
      abort();
      break;
  }

  return NULL;
}

const double *CBC_LINKAGE
Cbc_getRowPrice(Cbc_Model *model)
{
  switch (model->lastOptimization) {
    case ModelNotOptimized:
      fprintf( stderr, "Information not available, model was not optimized yet.\n");
      abort();
      break;
    case ContinuousOptimization:
      return model->solver_->getRowPrice();
    case IntegerOptimization:
      fprintf( stderr, "Information only available when optimizing continuous models.\n");
      abort();
      break;
  }

  return NULL;
}

int CBC_LINKAGE
Cbc_numberSavedSolutions(Cbc_Model *model)
{
  switch (model->lastOptimization) {
    case ModelNotOptimized:
      fprintf( stderr, "Information not available, model was not optimized yet.\n");
      abort();
      break;
    case ContinuousOptimization:
      if (model->solver_->isProvenOptimal())
        return 1;
      else
        return 0;
    case IntegerOptimization:
      return model->mipNumSavedSolutions;
  }

  return 0;
}

const double *CBC_LINKAGE
Cbc_savedSolution(Cbc_Model *model, int whichSol)
{
  switch (model->lastOptimization) {
    case ModelNotOptimized:
      fprintf( stderr, "Information not available, model was not optimized yet.\n");
      abort();
      break;
    case ContinuousOptimization:
      fprintf( stderr, "Information only available when optimizing integer models.\n");
      abort();
      break;
    case IntegerOptimization:
      if (model->mipNumSavedSolutions == 0) {
        fprintf(stderr, "No solution found in last optimization.\n");
        fflush(stderr);
        abort();
      }
      if (whichSol>=model->mipNumSavedSolutions || whichSol<0) {
        fprintf(stderr, "Invalid solution number, should be in [0,%d]", model->mipNumSavedSolutions-1);
        fflush(stderr);
        abort();
      }
      return model->mipSavedSolution->operator[](whichSol).data();
  }

  return NULL;
}

double CBC_LINKAGE
Cbc_savedSolutionObj(Cbc_Model *model, int whichSol)
{
  switch (model->lastOptimization) {
    case ModelNotOptimized:
      fprintf( stderr, "Information not available, model was not optimized yet.\n");
      abort();
      break;
    case ContinuousOptimization:
      fprintf( stderr, "Information only available when optimizing integer models.\n");
      abort();
      break;
    case IntegerOptimization:
      if (model->mipNumSavedSolutions == 0) {
        fprintf(stderr, "No solution found in last optimization.\n");
        fflush(stderr);
        abort();
      }
      if (whichSol>=model->mipNumSavedSolutions || whichSol<0) {
        fprintf(stderr, "Invalid solution number, should be in [0,%d]", model->mipNumSavedSolutions-1);
        fflush(stderr);
        abort();
      }
      return (*model->mipSavedSolutionObj)[whichSol];
  }

  return COIN_DBL_MAX;
}

const double *CBC_LINKAGE
Cbc_getColSolution(Cbc_Model *model)
{
  if (model->lastOptimization == ModelNotOptimized) {
      fprintf( stderr, "Information not available, model was not optimized yet.\n");
      abort();
  }

  return model->x;
}

/** @brief Upper bound of ranged constraint
  *
  * @param model problem object
  * @param row row index
  * @return row upper bound
  **/
double CBC_LINKAGE
Cbc_getRowUB(Cbc_Model *model, int row) {
  if (row<model->solver_->getNumRows()) {
    return model->solver_->getRowUpper()[row];
  } else {
    int nridx = row - model->solver_->getNumRows();
    return model->rUB[nridx];
  }
}

/** @brief Lower bound of ranged constraint
  *
  * @param model problem object
  * @param row row index
  * @return row lower bound
  **/
double CBC_LINKAGE Cbc_getRowLB(Cbc_Model *model, int row) {
  if (row<model->solver_->getNumRows()) {
    return model->solver_->getRowLower()[row];
  } else {
    int nridx = row - model->solver_->getNumRows();
    return model->rLB[nridx];
  }
}

char CBC_LINKAGE Cbc_checkFeasibility(Cbc_Model *model, const double x[],
    double *maxViolRow, int *rowIdx,
    double *maxViolCol, int *colIdx) {
  *maxViolRow = *maxViolCol = -1.0;
  *rowIdx = *colIdx = -1;
  const double primalTol = model->dbl_param[DBL_PARAM_PRIMAL_TOL];
  const double intTol = model->dbl_param[DBL_PARAM_INT_TOL];

  char feasible = 1;
  int nRows = Cbc_getNumRows(model);
  for ( int i=0 ; (i<nRows) ; ++i ) {
    int nzRow = Cbc_getRowNz(model, i);
    const int *cidx = Cbc_getRowIndices(model, i);
    const double *coef = Cbc_getRowCoeffs(model, i);

    double lhs = 0.0;
    for ( int j=0 ; (j<nzRow) ; ++j ) {
      int ic = cidx[j];
      lhs += x[ic] * coef[j];
    }

    double rowUB = Cbc_getRowUB(model, i);
    double rowLB = Cbc_getRowLB(model, i);

    double viol = 0.0;

    if (lhs>rowUB) {
      viol = lhs-rowUB;
    } else {
      if (lhs<rowLB) {
        viol = rowLB-lhs;
      }
    }

    if (viol>(*maxViolRow)) {
      if (viol>primalTol)
        feasible = 0;
      *maxViolRow = viol;
      *rowIdx = i;
    }
  } // all rows

  int nCols = Cbc_getNumCols(model);
  for ( int j=0 ; (j<nCols) ; ++j ) {
    const double clb = Cbc_getColLB(model, j);
    const double cub = Cbc_getColUB(model, j);

    double viol = 0.0;
    if (x[j]>cub) {
      viol = x[j] - cub;
    } else {
      if (x[j]<clb) {
        viol = clb-x[j];
      }
    }
    if (viol>primalTol)
      feasible = 0;

    if (Cbc_isInteger(model, j)) {
      double vint = floor(x[j] + 0.5);
      double intviol = fabs(x[j]-vint);
      if (intviol > intTol)
        feasible = 0;
      viol = std::max(viol, intTol);
    }

    if ( viol > *maxViolCol ) {
      *maxViolCol = viol;
      *colIdx = j;
    }
  } // all columns

  return feasible;
}

int CBC_LINKAGE
Cbc_isContinuousUnbounded(Cbc_Model *model) {
  switch (model->lastOptimization) {
    case ModelNotOptimized:
      fprintf( stderr, "Information not available, model was not optimized yet.\n");
      abort();
      break;
    case ContinuousOptimization:
      return model->solver_->isProvenDualInfeasible();
    case IntegerOptimization:
      return model->mipIsContinuousUnbounded;
  }

  return false;
}


int CBC_LINKAGE
Cbc_isNodeLimitReached(Cbc_Model *model) {
  switch (model->lastOptimization) {
    case ModelNotOptimized:
      fprintf( stderr, "Information not available, model was not optimized yet.\n");
      abort();
      break;
    case ContinuousOptimization:
      fprintf( stderr, "Information not available when optimizing continuous models.\n");
      abort();
      break;
    case IntegerOptimization:
      return model->mipIsNodeLimitReached;
  }

  return false;
}


int CBC_LINKAGE
Cbc_isSecondsLimitReached(Cbc_Model *model) {
  switch (model->lastOptimization) {
    case ModelNotOptimized:
      fprintf( stderr, "Information not available, model was not optimized yet.\n");
      abort();
      break;
    case ContinuousOptimization:
      fprintf( stderr, "Information only available when optimizing integer models.\n");
      abort();
      break;
    case IntegerOptimization:
      return model->mipIsSecondsLimitReached;
  }

  return false;
}

int CBC_LINKAGE
Cbc_isSolutionLimitReached(Cbc_Model *model) {
  switch (model->lastOptimization) {
    case ModelNotOptimized:
      fprintf( stderr, "Information not available, model was not optimized yet.\n");
      abort();
      break;
    case ContinuousOptimization:
      fprintf( stderr, "Information only available when optimizing integer models.\n");
      abort();
      break;
    case IntegerOptimization:
      return model->mipIsSolutionLimitReached;
  }

  return false;
}

int CBC_LINKAGE
Cbc_isInitialSolveAbandoned(Cbc_Model *model) {
  switch (model->lastOptimization) {
    case ModelNotOptimized:
      fprintf( stderr, "Information not available, model was not optimized yet.\n");
      abort();
      break;
    case ContinuousOptimization:
      fprintf( stderr, "Information only available when optimizing integer models.\n");
      abort();
      break;
    case IntegerOptimization:
      return model->mipIsInitialSolveAbandoned;
  }

  return false;
}

int CBC_LINKAGE
Cbc_isInitialSolveProvenOptimal(Cbc_Model *model) {
  switch (model->lastOptimization) {
    case ModelNotOptimized:
      fprintf( stderr, "Information not available, model was not optimized yet.\n");
      abort();
      break;
    case ContinuousOptimization:
      fprintf( stderr, "Information only available when optimizing integer models.\n");
      abort();
      break;
    case IntegerOptimization:
      return model->mipIsInitialSolveProvenOptimal;
  }

  return false;
}


int CBC_LINKAGE
Cbc_isInitialSolveProvenPrimalInfeasible(Cbc_Model *model) {
  switch (model->lastOptimization) {
    case ModelNotOptimized:
      fprintf( stderr, "Information not available, model was not optimized yet.\n");
      abort();
      break;
    case ContinuousOptimization:
      fprintf( stderr, "Information only available when optimizing integer models.\n");
      abort();
      break;
    case IntegerOptimization:
      return model->mipIsInitialSolveProvenPrimalInfeasible;
  }

  return false;

}

double CBC_LINKAGE
Cbc_getObjSense(Cbc_Model *model) {
  return model->solver_->getObjSense();
}

void CBC_LINKAGE
Cbc_setObjSense(Cbc_Model *model, double sense)
{
  Cbc_flush(model);
  model->solver_->setObjSense(sense);
}

void CBC_LINKAGE
Cbc_setRowLower(Cbc_Model *model, int index, double value)
{
  Cbc_flush(model);
  VALIDATE_ROW_INDEX(index, model);

  OsiClpSolverInterface *solver = model->solver_;
  solver->setRowLower(index, value);
}

void CBC_LINKAGE
Cbc_setRowUpper(Cbc_Model *model, int index, double value)
{
  Cbc_flush(model);
  VALIDATE_ROW_INDEX(index, model);
  OsiClpSolverInterface *solver = model->solver_;
  solver->setRowUpper(index, value);
}

void CBC_LINKAGE
Cbc_setRowRHS(Cbc_Model *model, int row, double rhs)
{
  VALIDATE_ROW_INDEX(row, model);

  Cbc_flush(model);
  char sense = Cbc_getRowSense(model, row);
  switch (sense)
  {
    case 'L':
      Cbc_setRowUpper(model, row, rhs);
      break;
    case 'G':
      Cbc_setRowLower(model, row, rhs);
      break;
    case 'E':
      Cbc_setRowLower(model, row, rhs);
      Cbc_setRowUpper(model, row, rhs);
      break;
    default:
      fprintf(stderr, "Could not change RHS in row %d to %g in row with sense: %c\n",
          row, rhs, sense);
      abort();
  }
}

/** @brief Constraint lower bounds
  *
  * @param model problem object
  * @return vector with lower bounds of constraints
  **/
const double *CBC_LINKAGE
Cbc_getRowLower(Cbc_Model *model)
{
  Cbc_flush(model);
  OsiClpSolverInterface *solver = model->solver_;
  return solver->getRowLower();
}

/** @brief Constraint upper bounds
  *
  * @param model problem object
  * @return constraint upper bounds
  **/
const double *CBC_LINKAGE
Cbc_getRowUpper(Cbc_Model *model)
{
  Cbc_flush(model);
  OsiClpSolverInterface *solver = model->solver_;
  return solver->getRowUpper();
}


const double *CBC_LINKAGE
Cbc_getRowActivity(Cbc_Model *model) {
  if ( model->lastOptimization == ModelNotOptimized ) {
    fprintf( stderr, "Information not available, model was not optimized yet.\n");
    abort();
  }

  return model->rActv;
}


const double *CBC_LINKAGE
Cbc_getRowSlack(Cbc_Model *model) {
  if (model->lastOptimization==ModelNotOptimized) {
      fprintf( stderr, "Information not available, model was not optimized yet.\n");
      abort();
  }

  return model->rSlk;
}

const double *CBC_LINKAGE
Cbc_getColLower(Cbc_Model *model)
{
  Cbc_flush(model);
  return model->solver_->getColLower();
}

const double *CBC_LINKAGE
Cbc_getColUpper(Cbc_Model *model)
{
  Cbc_flush(model);
  return model->solver_->getColUpper();
}

double CBC_LINKAGE Cbc_getColObj(Cbc_Model *model, int colIdx) {
  VALIDATE_COL_INDEX(colIdx, model);

  if (colIdx < model->solver_->getNumCols()) {
    return model->solver_->getObjCoefficients()[colIdx];
  } else {
    int ncIdx = colIdx - model->solver_->getNumCols();
    return model->cObj[ncIdx];
  }
}

double CBC_LINKAGE Cbc_getColLB(Cbc_Model *model, int colIdx) {
  VALIDATE_COL_INDEX(colIdx, model);

  if (colIdx < model->solver_->getNumCols()) {
    return model->solver_->getColLower()[colIdx];
  } else {
    int ncIdx = colIdx - model->solver_->getNumCols();
    return model->cLB[ncIdx];
  }
}

double CBC_LINKAGE Cbc_getColUB(Cbc_Model *model, int colIdx) {
  VALIDATE_COL_INDEX(colIdx, model);

  if (colIdx < model->solver_->getNumCols()) {
    return model->solver_->getColUpper()[colIdx];
  } else {
    int ncIdx = colIdx - model->solver_->getNumCols();
    return model->cUB[ncIdx];
  }
}

double CBC_LINKAGE
Cbc_getBestPossibleObjValue(Cbc_Model *model) {
  switch (model->lastOptimization) {
    case ModelNotOptimized:
      fprintf( stderr, "Information not available, model was not optimized yet.\n");
      abort();
      break;
    case ContinuousOptimization:
      return model->solver_->getObjValue();
    case IntegerOptimization:
      return model->mipBestPossibleObjValue;
  }

  return COIN_DBL_MIN;
}

const double *CBC_LINKAGE
Cbc_getObjCoefficients(Cbc_Model *model)
{
  Cbc_flush(model);
  return model->solver_->getObjCoefficients();
}

void CBC_LINKAGE
Cbc_setObjCoeff(Cbc_Model *model, int index, double value)
{
  Cbc_flush( model);
  VALIDATE_COL_INDEX(index, model);

  model->solver_->setObjCoeff( index, value );
}

void CBC_LINKAGE
Cbc_setColLower(Cbc_Model *model, int index, double value)
{
  Cbc_flush(model);
  VALIDATE_COL_INDEX(index, model);
  model->solver_->setColLower( index, value );
}

void CBC_LINKAGE
Cbc_setColUpper(Cbc_Model *model, int index, double value)
{
  Cbc_flush(model);
  VALIDATE_COL_INDEX(index, model);
  model->solver_->setColUpper( index, value );
}


const double *CBC_LINKAGE
Cbc_bestSolution(Cbc_Model *model)
{
  switch (model->lastOptimization) {
    case ModelNotOptimized:
      fprintf( stderr, "Information not available, model was not optimized yet.\n");
      abort();
      break;
    case ContinuousOptimization:
      if (!model->solver_->getModelPtr()->primalFeasible())
        return NULL;
      return model->solver_->getColSolution();
    case IntegerOptimization:
      if (model->mipNumSavedSolutions > 0 && model->mipBestSolution)
        return VEC_PTR(model->mipBestSolution);
      else
        return NULL;
  }

  return NULL;
}

int CBC_LINKAGE
Cbc_isInteger(Cbc_Model *model, int i)
{
  Cbc_flush(model);
  VALIDATE_COL_INDEX( i, model );
  return model->solver_->isInteger(i);
}

int CBC_LINKAGE
Cbc_getNodeCount(Cbc_Model *model) {
  switch (model->lastOptimization) {
    case ModelNotOptimized:
      fprintf( stderr, "Information not available, model was not optimized yet.\n");
      abort();
      break;
    case ContinuousOptimization:
      fprintf( stderr, "Information only available when optimizing integer models.\n");
      abort();
      break;
    case IntegerOptimization:
      return model->mipNodeCount;
  }

  return false;
}


/** Return a copy of this model */
Cbc_Model *CBC_LINKAGE
Cbc_clone(Cbc_Model *model)
{
  Cbc_flush(model);
  Cbc_Model *result = new Cbc_Model();

  result->solver_ = new OsiClpSolverInterface(*model->solver_);
  result->solver_->setIntParam(OsiNameDiscipline, 1);

  result->relax_ = model->relax_;

  result->inc_callback = model->inc_callback;
  result->progress_info_callback = model->progress_info_callback;
  result->progressInfoData = model->progressInfoData;
  result->userCallBack = model->userCallBack;

  result->cut_callback = model->cut_callback;
  result->cutCBData = model->cutCBData;
  result->cutCBhowOften = model->cutCBhowOften;
  result->cutCBAtSol = model->cutCBAtSol;

  /* Lazy constraints. These are part of the model's definition, not a cache of
   * a previous solve, so a clone that omitted them would silently solve a
   * *relaxation* of what was cloned -- and report it as proven optimal. On a
   * TSP with subtour elimination as lazy constraints that is the difference
   * between the tour optimum and the assignment bound. CglStored's copy
   * constructor deep-copies its OsiCuts, so the clone owns its own cuts and
   * can accumulate more independently. */
  result->lazyConstrs =
    model->lazyConstrs ? new CglStored(*model->lazyConstrs) : NULL;

  result->obj_value = model->obj_value;

  result->lastOptimization = model->lastOptimization;
  result->standaloneSppPending = model->standaloneSppPending;

  if (model->slack) {
    result->slack = new std::vector<double>(model->slack->begin(), model->slack->end());
  }
  else {
    result->slack = NULL;
  }

  result->icAppData = model->icAppData;

  if (model->colNameIndex) {
    Cbc_storeNameIndexes(result, 1);
    fillAllNameIndexes(result);
  } else {
    result->colNameIndex = NULL;
    result->rowNameIndex = NULL;
  }

  Cbc_iniBuffer(result);

  if (model->iniSol) {
    result->iniSol = new std::vector<double>( model->iniSol->begin(), model->iniSol->end() );
    result->iniObj = model->iniObj;
  }
  else
  {
    result->iniSol = NULL;
    result->iniObj = COIN_DBL_MAX;
  }

  /* MIPStart */
  if (model->nColsMS) {
    result->nColsMS = model->nColsMS;
    result->colNamesMS = (char **) xmalloc( sizeof(char *)*model->nColsMS );
    result->charSpaceMS = model->charSpaceMS;
    result->colNamesMS[0] = (char *) xmalloc( result->charSpaceMS );
    memcpy( result->colNamesMS[0], model->colNamesMS[0], model->charSpaceMS );
    for ( int i=1 ; (i<model->nColsMS) ; ++i )
      result->colNamesMS[i] = result->colNamesMS[i-1] + strlen(result->colNamesMS[i-1]) + 1;
    result->colValuesMS = (double*)xmalloc(sizeof(double)*result->nColsMS);
    memcpy(result->colValuesMS, model->colValuesMS, sizeof(double)*result->nColsMS);
  }
  else
  {
    result->nColsMS = 0;
    result->colNamesMS = NULL;
    result->colValuesMS = NULL;
    result->charSpaceMS = 0;
  }

  /* SOSs */
  if ( model->nSos ) {
    result->nSos = model->nSos;
    result->sosSize = model->sosSize;
    result->sosElSize = model->sosElSize;

    result->sosCap = result->nSos;
    result->sosElCap = model->sosElCap;

    result->sosRowStart = (int*) xmalloc( sizeof(int)*(result->sosCap+1) );
    result->sosEl = (int*) xmalloc( sizeof(int)*(result->sosElCap) );
    result->sosElWeight = (double*) xmalloc( sizeof(double)*(result->sosElCap) );

    memcpy( result->sosRowStart, model->sosRowStart, sizeof(int)*(result->nSos+1) );
    memcpy( result->sosEl, model->sosEl, sizeof(int)*(result->sosElSize) );
    memcpy( result->sosElWeight, model->sosElWeight, sizeof(double)*(result->sosElSize) );
  }

#ifdef CBC_THREAD
  pthread_mutex_init(&(result->cbcMutexCG), NULL);
  pthread_mutex_init(&(result->cbcMutexEvent), NULL);
#endif

  // copying parameters
  result->lp_method = model->lp_method;
  result->reopt_method = model->reopt_method;
  result->reopt_pert_value = model->reopt_pert_value;
  result->reopt_presolve = model->reopt_presolve;
  result->dualp = model->dualp;

  memcpy(result->int_param, model->int_param, sizeof(result->int_param));
  result->randomSeedSet = model->randomSeedSet;
  memcpy(result->dbl_param, model->dbl_param, sizeof(result->dbl_param));

  result->vcbcOptions = model->vcbcOptions;
  result->cbcOptions = model->cbcOptions;

  result->mipStatus = model->mipStatus;
  result->mipSecStatus = model->mipSecStatus;
  result->mipIsAbandoned = model->mipIsAbandoned;
  result->mipIsProvenOptimal = model->mipIsProvenOptimal;
  result->mipIsProvenInfeasible = model->mipIsProvenInfeasible;
  result->mipIsContinuousUnbounded = model->mipIsContinuousUnbounded;
  result->mipIsNodeLimitReached = model->mipIsNodeLimitReached;
  result->mipIsSecondsLimitReached = model->mipIsSecondsLimitReached;
  result->mipIsSolutionLimitReached = model->mipIsSolutionLimitReached;
  result->mipIsInitialSolveAbandoned = model->mipIsInitialSolveAbandoned;
  result->mipIsInitialSolveProvenOptimal = model->mipIsInitialSolveProvenOptimal;
  result->mipIsInitialSolveProvenPrimalInfeasible = model->mipIsInitialSolveProvenPrimalInfeasible;
  result-> mipBestPossibleObjValue = model-> mipBestPossibleObjValue;
  result->mipNumSavedSolutions = model->mipNumSavedSolutions;
  result->mipNodeCount = model->mipNodeCount;

  result->problemSummaryPrinted = model->problemSummaryPrinted;

  if (model->mipSavedSolution) {
    result->mipSavedSolution = new std::vector< std::vector<double> >(model->mipSavedSolution->begin(), model->mipSavedSolution->end());
    result->mipSavedSolutionObj = new std::vector<double>(model->mipSavedSolutionObj->begin(), model->mipSavedSolutionObj->end());
    result->mipBestSolution = new std::vector<double>(model->mipBestSolution->begin(), model->mipBestSolution->end());
    result->mipRowActivity = new std::vector<double>(model->mipRowActivity->begin(), model->mipRowActivity->end());
  } else {
    result->mipSavedSolution = NULL;
    result->mipSavedSolutionObj = NULL;
    result->mipBestSolution = NULL;
    result->mipRowActivity = NULL;
  }

  return result;
}

/* returns a copy of solver, without copying the current solution */
OsiClpSolverInterface* Cbc_cloneSolver(OsiClpSolverInterface *solver) {
  OsiClpSolverInterface *newSolver = new OsiClpSolverInterface();

  newSolver->setIntParam(OsiNameDiscipline, 1);
  newSolver->loadProblem(*solver->getMatrixByCol(), solver->getColLower(), solver->getColUpper(),
                         solver->getObjCoefficients(), solver->getRowLower(), solver->getRowUpper());

  for (int i = 0; i < solver->getNumCols(); i++) {
      newSolver->setColName(i, solver->getColName(i));

      if (solver->isInteger(i)) {
          newSolver->setInteger(i);
      } else {
          newSolver->setContinuous(i);
      }
  }

  for (int i = 0; i < solver->getNumRows(); i++) {
      newSolver->setRowName(i, solver->getRowName(i));
  }

  std::string probName;
  solver->getStrParam(OsiProbName, probName);
  newSolver->setStrParam(OsiProbName, probName);

  newSolver->setObjSense(solver->getObjSense());

  return newSolver;
}


/** Discards the current solution, putting the model to an unsolved state */
void CBC_LINKAGE
Cbc_reset(Cbc_Model *model)
{
  Cbc_flush(model);

  OsiClpSolverInterface *newSolver = Cbc_cloneSolver(model->solver_);
  delete model->solver_;
  model->solver_ = newSolver;

  model->lastOptimization = ModelNotOptimized;
  Cbc_cleanOptResults(model);

  if (model->mipSavedSolution) {
    delete model->mipSavedSolution;
    delete model->mipSavedSolutionObj;
    delete model->mipBestSolution;
    delete model->mipRowActivity;
    model->mipSavedSolution = NULL;
    model->mipSavedSolutionObj = NULL;
    model->mipBestSolution = NULL;
    model->mipRowActivity = NULL;
  }
}

/** Set this the variable to be continuous */
void CBC_LINKAGE
Cbc_setContinuous(Cbc_Model *model, int iColumn)
{
  Cbc_flush(model);
  VALIDATE_COL_INDEX( iColumn, model );

  model->solver_->setContinuous(iColumn);
}

/** Set this the variable to be integer */
void CBC_LINKAGE
Cbc_setInteger(Cbc_Model *model, int iColumn)
{
  Cbc_flush(model);
  VALIDATE_COL_INDEX( iColumn, model );

  model->solver_->setInteger(iColumn);
}

/** Change matrix coefficients */
void CBC_LINKAGE
Cbc_modifyCoefficient(Cbc_Model *model, int row, int column, double newValue )
{
  Cbc_flush(model);
  VALIDATE_ROW_INDEX(row, model);
  VALIDATE_COL_INDEX(column, model);

  model->solver_->modifyCoefficient(row, column, newValue);
}

/** Adds a new column */
void CBC_LINKAGE
Cbc_addCol(Cbc_Model *model, const char *name, double lb,
  double ub, double obj, char isInteger,
  int nz, int *rows, double *coefs)
{
  OsiClpSolverInterface *solver = model->solver_;

  if (nz >= 1 && model->rStart && model->rStart[model->nRows] >= 1) {
    // new columns have reference to rows which have references to columns, flushing
    Cbc_flush(model);
  }

  Cbc_addColBuffer( model, name, nz, rows, coefs,  lb, ub, obj,  isInteger );

  if (model->colNameIndex)
  {
    // Keyed the same way Cbc_flushCols() will eventually name this column on
    // the actual solver (see Cbc_rowColNameOrDefault()), so a later
    // Cbc_getColNameIndex() lookup stays consistent even for unnamed columns.
    int newColIdx = Cbc_getNumCols(model)-1;
    NameIndex &colNameIndex = *((NameIndex  *)model->colNameIndex);
    colNameIndex[Cbc_rowColNameOrDefault('c', name, newColIdx)] = newColIdx;
  }
}

/** Adds a new row */
void CBC_LINKAGE
Cbc_addRow(Cbc_Model *model, const char *name, int nz,
  const int *cols, const double *coefs, char sense, double rhs)
{
  if (nz == 0)
    return;

  if (nz >= 1 && model->cStart && model->cStart[model->nCols] >= 1) {
    // new rows have reference to columns which have references to rows, flushing
    Cbc_flush(model);
  }

  double rowLB = -DBL_MAX, rowUB = DBL_MAX;
  switch (toupper(sense)) {
  case '=':
    rowLB = rowUB = rhs;
    break;
  case 'E':
    rowLB = rowUB = rhs;
    break;
  case '<':
    rowUB = rhs;
    break;
  case 'L':
    rowUB = rhs;
    break;
  case '>':
    rowLB = rhs;
    break;
  case 'G':
    rowLB = rhs;
    break;
  default:
    fprintf(stderr, "unknown row sense %c.", toupper(sense));
    abort();
  }

  Cbc_addRowBuffer(model, nz, cols, coefs, rowLB, rowUB, name);

  if (model->rowNameIndex)
  {
    // Keyed the same way Cbc_flushRows() will eventually name this row on
    // the actual solver (see Cbc_rowColNameOrDefault()), so a later
    // Cbc_getRowNameIndex() lookup stays consistent even for unnamed rows.
    int newRowIdx = Cbc_getNumRows(model)-1;
    NameIndex &rowNameIndex = *((NameIndex  *)model->rowNameIndex);
    rowNameIndex[Cbc_rowColNameOrDefault('r', name, newRowIdx)] = newRowIdx;
  }
}


void CBC_LINKAGE
Cbc_addLazyConstraint(Cbc_Model *model, int nz,
  int *cols, double *coefs, char sense, double rhs)
{
  if (model->lazyConstrs==NULL)
    model->lazyConstrs = new CglStored();

  OsiRowCut orc;
  orc.setRow( nz, cols, coefs );

  orc.setLb(-DBL_MAX);
  orc.setUb(DBL_MAX);

  switch (toupper(sense)) {
  case '=':
    orc.setLb(rhs);
    orc.setUb(rhs);
    break;
  case 'E':
    orc.setLb(rhs);
    orc.setUb(rhs);
    break;
  case '<':
    orc.setUb(rhs);
    break;
  case 'L':
    orc.setUb(rhs);
    break;
  case '>':
    orc.setLb(rhs);
    break;
  case 'G':
    orc.setLb(rhs);
    break;
  default:
    fprintf(stderr, "unknown row sense %c.", toupper(sense));
    abort();
  }

  model->lazyConstrs->addCut(orc);
}

void CBC_LINKAGE
Cbc_readMIPStart(Cbc_Model *model, const char fileName[]) {
  std::vector< std::pair< std::string, double > > colValues;
  double obj;
  CoinMessages generalMessages = model->solver_->getModelPtr()->messages();
  CoinMessageHandler *messHandler = model->solver_->messageHandler();
  CbcMipStart::read(model->solver_, fileName, colValues, obj, messHandler, &generalMessages);

  char **cnames = new char*[colValues.size()];
  size_t charSpace = 0;
  for ( int i=0 ; (i<(int)colValues.size()) ; ++i )
    charSpace += colValues[i].first.size() + 1;
  cnames[0] = new char[charSpace];
  for ( int i=1 ; (i<(int)colValues.size()) ; ++i )
    cnames[i] = cnames[i-1] + colValues[i-1].first.size() + 1;

  double *cval = new double[colValues.size()];
  for ( int i=0 ; (i<(int)colValues.size()) ; ++i ) {
    cval[i] = colValues[i].second;
    strcpy(cnames[i], colValues[i].first.c_str());
  }

  Cbc_setMIPStart(model, colValues.size(), (const char **) cnames, cval);
  delete[] cnames[0];
  delete[] cnames;
  delete[] cval;
}

void CBC_LINKAGE
Osi_addRow(void *osi, const char *name, int nz,
  const int *cols, const double *coefs, char sense, double rhs)
{
  OsiSolverInterface *solver = (OsiSolverInterface *) osi;
  double rowLB = -DBL_MAX, rowUB = DBL_MAX;
  switch (toupper(sense)) {
  case '=':
    rowLB = rowUB = rhs;
    break;
  case 'E':
    rowLB = rowUB = rhs;
    break;
  case '<':
    rowUB = rhs;
    break;
  case 'L':
    rowUB = rhs;
    break;
  case '>':
    rowLB = rhs;
    break;
  case 'G':
    rowLB = rhs;
    break;
  default:
    fprintf(stderr, "unknown row sense %c.", toupper(sense));
    abort();
  }

  solver->addRow(nz, cols, coefs, rowLB, rowUB);
  solver->setRowName(solver->getNumRows()-1, std::string(name));
}

void CBC_LINKAGE
Osi_setObjSense(void *osi, double sense)
{
  OsiSolverInterface *solver = (OsiSolverInterface *) osi;
  solver->setObjSense(sense);
}

void CBC_LINKAGE
Cbc_deleteRows(Cbc_Model *model, int numRows, const int rows[])
{
  Cbc_flush(model);
  OsiSolverInterface *solver = model->solver_;

  if (model->rowNameIndex)
  {
    NameIndex &rowNameIndex = *((NameIndex  *)model->rowNameIndex);
    for ( int i=0 ; i<numRows; ++i )
      rowNameIndex.erase(solver->getRowName(rows[i]));
  }

  solver->deleteRows(numRows, rows);

  if (model->rowNameIndex) {
    int nRows = Cbc_getNumRows(model);
    NameIndex &rowNameIndex = *((NameIndex  *)model->rowNameIndex);
    for ( int i=0 ; i<nRows ; ++i ) {
      rowNameIndex[solver->getRowName(i)] = i;
    }
  } // updating row indexes
}

void CBC_LINKAGE
Cbc_deleteCols(Cbc_Model *model, int numCols, const int cols[])
{
  Cbc_flush(model);
  OsiSolverInterface *solver = model->solver_;

  if (model->colNameIndex)
  {
    NameIndex &colNameIndex = *((NameIndex  *)model->colNameIndex);
    for ( int i=0 ; i<numCols; ++i )
      colNameIndex.erase(solver->getColName(cols[i]));
  }

  solver->deleteCols(numCols, cols);

  if (model->colNameIndex) {
    int nCols = Cbc_getNumCols(model);
    NameIndex &colNameIndex = *((NameIndex  *)model->colNameIndex);
    for ( int i=0 ; i<nCols ; ++i ) {
      colNameIndex[solver->getColName(i)] = i;
    }
  } // updating column indexes

}

Cbc_Column CBC_LINKAGE Cbc_getColumn(Cbc_Model *model, int colIdx ) {
  Cbc_Column result;

  result.nz = Cbc_getColNz(model, colIdx);
  result.idx = Cbc_getColIndices(model, colIdx);
  result.coef = Cbc_getColCoeffs(model, colIdx);
  result.lb = Cbc_getColLB(model, colIdx);
  result.ub = Cbc_getColUB(model, colIdx);
  result.integer = Cbc_isInteger(model, colIdx);

  return result;
}


Cbc_Row CBC_LINKAGE Cbc_getRow( Cbc_Model *model, int rowIdx ) {
  Cbc_Row result;

  result.nz = Cbc_getRowNz( model, rowIdx );
  result.idx = Cbc_getRowIndices( model, rowIdx );
  result.coef = Cbc_getRowCoeffs( model, rowIdx );
  result.rhs = Cbc_getRowRHS( model, rowIdx );
  result.lb = Cbc_getRowLB( model, rowIdx );
  result.ub = Cbc_getRowUB( model, rowIdx );
  result.sense = Cbc_getRowSense( model, rowIdx );

  return result;
}



/** Add SOS constraints to the model using row-order matrix */
void CBC_LINKAGE
Cbc_addSOS(Cbc_Model *model, int numRows, const int *rowStarts,
  const int *colIndices, const double *weights, const int type)
{
  int newEl = rowStarts[numRows] - rowStarts[0];

  if (numRows + model->nSos > model->sosCap) {
    int prevCap = model->sosCap;
    if (prevCap) {
      model->sosCap = std::max( 2*model->sosCap, numRows + model->nSos);
      model->sosRowStart = (int *) xrealloc(model->sosRowStart, sizeof(int)*(model->sosCap+1) );
      model->sosType = (int *) xrealloc(model->sosType, sizeof(int)*(model->sosCap) );
    } else {
      model->sosCap = std::max(1024, numRows);
      model->sosRowStart = (int *) xmalloc(sizeof(int)*(model->sosCap+1) );
      model->sosType = (int *) xmalloc(sizeof(int)*(model->sosCap) );
      model->sosRowStart[0] = 0;
      model->sosElCap = std::max(8192, newEl);
      model->sosEl = (int *) xmalloc( sizeof(int)*model->sosElCap );
      model->sosElWeight = (double *) xmalloc( sizeof(double)*model->sosElCap );
      model->sosElSize = 0;
      model->nSos = 0;
    }
  }

  for ( int i=0 ; i<numRows ; ++i )
    model->sosType[model->nSos+i] = type;

  if ( model->sosElSize + newEl > model->sosElCap ) {
    model->sosElCap = std::max( 2*model->sosElCap, model->sosElSize + newEl );
    model->sosEl = (int *) xrealloc( model->sosEl, sizeof(int)*model->sosElCap );
    model->sosElWeight  = (double *) xrealloc( model->sosElWeight, sizeof(double)*model->sosElCap );
  }

  memcpy( model->sosEl + model->sosElSize, colIndices, sizeof(int)*newEl );
  memcpy( model->sosElWeight + model->sosElSize, weights, sizeof(double)*newEl );

  for ( int i=0 ; (i<numRows) ; ++i ) {
    int size = rowStarts[i+1] - rowStarts[i];
    model->sosRowStart[model->nSos+1] = model->sosRowStart[model->nSos] + size;
    model->nSos++;
  }

  model->sosElSize += newEl;
}


/** @brief Queries the number os SOS objects */
int CBC_LINKAGE Cbc_numberSOS(Cbc_Model *model) {
  return model->nSos;
}

void CBC_LINKAGE
Cbc_setMIPStart(Cbc_Model *model, int count, const char **colNames, const double colValues[])
{
  if (model->nColsMS) {
    if (model->colNamesMS) {
      free( model->colNamesMS[0]);
      free( model->colNamesMS);
      model->colNamesMS = NULL;
    }
    free( model->colValuesMS );
    model->colValuesMS = NULL;
  }

  int nameSpace = 0;
  for ( int i=0 ; (i<count) ; ++i )
    nameSpace += strlen(colNames[i]);
  nameSpace += count;

  model->colValuesMS = (double *) xmalloc( sizeof(double)*count );
  model->colNamesMS = (char **) xmalloc( sizeof(char*)*count );
  model->charSpaceMS = sizeof(char)*nameSpace;
  model->colNamesMS[0] = (char *) xmalloc( model->charSpaceMS );


  for ( int i=1 ; (i<count) ; ++i )
    model->colNamesMS[i] = model->colNamesMS[i-1] + 1 + strlen(colNames[i-1]);

  for ( int i=0 ; (i<count) ; ++i )
    strcpy( model->colNamesMS[i], colNames[i] );

  memcpy(model->colValuesMS, colValues, sizeof(double)*count );
  model->nColsMS = count;
}

void CBC_LINKAGE
Cbc_setMIPStartI(Cbc_Model *model, int count, const int colIdxs[], const double colValues[])
{
  /* This entry point stores the start by *name*, translating the caller's
   * indices through the solver -- so the columns have to be on the solver
   * first. Cbc_addCol() only stages them, and OsiSolverInterface::getColName()
   * answers an out-of-range index with a synthesized placeholder ("C0000001")
   * rather than failing, so without this flush a start referring to any column
   * added since the last flush was recorded under a name no column has. It was
   * then quietly dropped when applied: no diagnostic, and the only externally
   * visible effect was the absence of the effect asked for. Building a model
   * and setting a start on it before any solve -- the obvious sequence, and the
   * one Cbc_setMIPStart() by name handles fine -- hit this every time. */
  Cbc_flush(model);

  OsiSolverInterface *solver = model->solver_;

  if (model->nColsMS) {
    if (model->colNamesMS) {
      free( model->colNamesMS[0]);
      free( model->colNamesMS);
      model->colNamesMS = NULL;
    }
    free( model->colValuesMS );
    model->colValuesMS = NULL;
  }

  int nameSpace = 0;
  for ( int i=0 ; (i<count) ; ++i )
    nameSpace += solver->getColName(colIdxs[i]).size();
  nameSpace += count;

  model->colValuesMS = (double *) xmalloc( sizeof(double)*count );
  model->colNamesMS = (char **) xmalloc( sizeof(char*)*count );
  model->charSpaceMS = sizeof(char)*nameSpace;
  model->colNamesMS[0] = (char *) xmalloc( model->charSpaceMS );

  for ( int i=1 ; (i<count) ; ++i )
    model->colNamesMS[i] = model->colNamesMS[i-1] + 1 + solver->getColName(colIdxs[i-1]).size();

  for ( int i=0 ; (i<count) ; ++i ) {
    strcpy( model->colNamesMS[i], solver->getColName(colIdxs[i]).c_str() );
    model->colValuesMS[i] = colValues[i];
  }

  memcpy(model->colValuesMS, colValues, sizeof(double)*count );
  model->nColsMS = count;
}


/** @brief Creates a new OsiClpSolverInterface and returns a pointer to an OsiSolverInterface object */
void * CBC_LINKAGE
Osi_newSolver()
{
  OsiClpSolverInterface *clp = new OsiClpSolverInterface();

  return dynamic_cast<OsiSolverInterface *>(clp);
}

void CBC_LINKAGE
Osi_setObjCoef(void *osi, int index, double obj)
{
  OsiSolverInterface *osis = (OsiSolverInterface *)osi;
  osis->setObjCoeff( index, obj );
}

/** @brief Solves initial LP relaxation */
void CBC_LINKAGE
Osi_initialSolve(void *osi)
{
  OsiSolverInterface *osis = ( OsiSolverInterface *)osi;
  osis->initialSolve();
}

/** @brief Reoptimizes linear program  */
void CBC_LINKAGE
Osi_resolve(void *osi)
{
  OsiSolverInterface *osis = ( OsiSolverInterface *)osi;
  osis->resolve();
}

/** @brief Performs branch and bound */
void CBC_LINKAGE
Osi_branchAndBound(void *osi)
{
  OsiSolverInterface *osis = ( OsiSolverInterface *)osi;
  osis->branchAndBound();
}

// solution query methods
/** @brief Checks if optimization was abandoned */
char CBC_LINKAGE
Osi_isAbandoned(void *osi)
{
  OsiSolverInterface *osis = ( OsiSolverInterface *)osi;
  return (char)osis->isAbandoned();
}

/** @brief Checks if optimal solution was found */
char CBC_LINKAGE
Osi_isProvenOptimal(void *osi)
{
  OsiSolverInterface *osis = ( OsiSolverInterface *)osi;
  return (char)osis->isProvenOptimal();
}

/** @brief Checks if problem is primal infeasible */
char CBC_LINKAGE
Osi_isProvenPrimalInfeasible(void *osi)
{
  OsiSolverInterface *osis = ( OsiSolverInterface *)osi;
  return (char)osis->isProvenPrimalInfeasible();
}

/** @brief Checks if problem is dual infeasible */
char CBC_LINKAGE
Osi_isProvenDualInfeasible(void *osi)
{
  OsiSolverInterface *osis = ( OsiSolverInterface *)osi;
  return (char)osis->isProvenDualInfeasible();
}

/** @brief Checks if primal objective limit was reached */
char CBC_LINKAGE
Osi_isPrimalObjectiveLimitReached(void *osi)
{
  OsiSolverInterface *osis = ( OsiSolverInterface *)osi;
  return (char)osis->isPrimalObjectiveLimitReached();
}

/** @brief Checks if dual objective limit was reached */
char CBC_LINKAGE
Osi_isDualObjectiveLimitReached(void *osi)
{
  OsiSolverInterface *osis = ( OsiSolverInterface *)osi;
  return (char)osis->isDualObjectiveLimitReached();
}

/** @brief Checks if iteration limit was reached */
char CBC_LINKAGE
Osi_isIterationLimitReached(void *osi)
{
  OsiSolverInterface *osis = ( OsiSolverInterface *)osi;
  return (char)osis->isIterationLimitReached();
}


int CBC_LINKAGE
Osi_getNumCols( void *osi )
{
  OsiSolverInterface *osiSolver = (OsiSolverInterface *) osi;
  return osiSolver->getNumCols();
}

/** @brief Computes instance features (can be used in machine learning methods) */
void CBC_LINKAGE Osi_compute_features(void *solver, double *features) {
  OsiFeatures::compute(features, (OsiSolverInterface *) solver);
}

/** @brief Number of instance features available */
int CBC_LINKAGE Osi_n_features() {
  return OsiFeatures::n;
}

/** @brief Name of feature i */
const char * CBC_LINKAGE Osi_feature_name(int i);


/** @brief Creates (it not yet) the conflict graph  */
void CBC_LINKAGE
Osi_checkCGraph( void *osi ) {
  OsiSolverInterface *solver = (OsiSolverInterface *)(osi);
  solver->checkCGraph();
}

/** @brief Returns the conflict graph */
const void * CBC_LINKAGE
Osi_CGraph( void *osi ) {
  OsiSolverInterface *solver = (OsiSolverInterface *)(osi);
  return solver->getCGraph();
}

size_t CBC_LINKAGE CG_nodes( void *cgraph ) {
  const CoinStaticConflictGraph *cg = (CoinStaticConflictGraph *)cgraph;
  return cg->size();
}

char CBC_LINKAGE CG_conflicting( void *cgraph, int n1, int n2 ) {
  const CoinStaticConflictGraph *cg = (CoinStaticConflictGraph *)cgraph;
  return (char) cg->conflicting(n1, n2);
}

/** @brief Density of the conflict graph */
double CBC_LINKAGE CG_density( void *cgraph ) {
  const CoinStaticConflictGraph *cg = (CoinStaticConflictGraph *)cgraph;
  return cg->density();
}


CGNeighbors CBC_LINKAGE CG_conflictingNodes(Cbc_Model *model, void *cgraph, size_t node) {
  CGNeighbors result;

#ifdef CBC_THREAD
    pthread_mutex_lock(&model->cbcMutexCG);
#endif

  if (model->cg_space < Cbc_getNumCols(model)*2) {
    if (model->cg_space) {
      free( model->cg_neighs);
      free(model->cg_iv);
    }

    model->cg_space = Cbc_getNumCols(model)*2;

    model->cg_neighs  = (size_t *) xmalloc( sizeof(size_t)*model->cg_space );
    model->cg_iv  = (char *) xmalloc( sizeof(char)*model->cg_space );
    memset(model->cg_iv, 0, sizeof(char)*model->cg_space);
  }

  const CoinStaticConflictGraph *cg = (CoinStaticConflictGraph *)cgraph;

  std::pair< size_t, const size_t* > r = cg->conflictingNodes( node, model->cg_neighs, model->cg_iv);
#ifdef CBC_THREAD
    pthread_mutex_unlock(&model->cbcMutexCG);
#endif

  result.n = r.first;
  result.neigh = r.second;

  return result;
}





/** @brief Returns column name in OsiSolverInterface object */
void CBC_LINKAGE
Osi_getColName( void *osi, int i, char *name, int maxLen )
{
  OsiSolverInterface *osiSolver = (OsiSolverInterface *) osi;
  strncpy( name, osiSolver->getColName(i).c_str(), maxLen );
}

/** @brief Returns column lower bounds in OsiSolverInterface object */
const double * CBC_LINKAGE
Osi_getColLower( void *osi )
{
  OsiSolverInterface *osiSolver = (OsiSolverInterface *) osi;
  return osiSolver->getColLower();
}

/** @brief Returns column upper bounds in OsiSolverInterface object */
const double * CBC_LINKAGE
Osi_getColUpper( void *osi )
{
  OsiSolverInterface *osiSolver = (OsiSolverInterface *) osi;
  return osiSolver->getColUpper();
}

/** @brief Returns integrality information for columns in OsiSolverInterface object */
int CBC_LINKAGE
Osi_isInteger( void *osi, int col )
{
  OsiSolverInterface *osiSolver = (OsiSolverInterface *) osi;
  return osiSolver->isInteger(col);
}

/** @brief Returns number of rows in OsiSolverInterface object */
int CBC_LINKAGE
Osi_getNumRows( void *osi )
{
  OsiSolverInterface *osiSolver = (OsiSolverInterface *) osi;
  return osiSolver->getNumRows();
}

/** @brief Returns number non-zeros in the constraint matrix */
int CBC_LINKAGE
Osi_getNumNz( void *osi )
{
  OsiSolverInterface *osiSolver = (OsiSolverInterface *) osi;
  return osiSolver->getNumElements();
}

/** @brief Returns number integer/binary variables */
int CBC_LINKAGE
Osi_getNumIntegers( void *osi )
{
  OsiSolverInterface *osiSolver = (OsiSolverInterface *) osi;
  return osiSolver->getNumIntegers();
}

int CBC_LINKAGE
Osi_getRowNz(void *osi, int row)
{
  OsiSolverInterface *osiSolver = (OsiSolverInterface *) osi;

  const CoinPackedMatrix *cpmRow = osiSolver->getMatrixByRow();
  return cpmRow->getVectorLengths()[row];
}

/** @brief Indices of variables that appear on a row */
const int *CBC_LINKAGE
Osi_getRowIndices(void *osi, int row)
{
  OsiSolverInterface *osiSolver = (OsiSolverInterface *) osi;

  const CoinPackedMatrix *cpmRow = osiSolver->getMatrixByRow();
  const CoinBigIndex *starts = cpmRow->getVectorStarts();
  const int *ridx = cpmRow->getIndices() + starts[row];
  return ridx;
}

/** @brief Coefficients of variables that appear on this row  */
const double *CBC_LINKAGE
Osi_getRowCoeffs(void *osi, int row)
{
  OsiSolverInterface *osiSolver = (OsiSolverInterface *) osi;

  const CoinPackedMatrix *cpmRow = osiSolver->getMatrixByRow();
  const CoinBigIndex *starts = cpmRow->getVectorStarts();
  const double *rcoef = cpmRow->getElements() + starts[row];
  return rcoef;
}

/** @brief Right hand side of a row  */
double CBC_LINKAGE
Osi_getRowRHS(void *osi, int row)
{
  OsiSolverInterface *osiSolver = (OsiSolverInterface *) osi;
  return osiSolver->getRightHandSide()[row];
}

/** @brief Sense a row
     * @param model problem object
     * @param row row index
     * @return row sense: E for =, L for <=, G for >= and R for ranged row
     **/
char CBC_LINKAGE
Osi_getRowSense(void *osi, int row)
{
  OsiSolverInterface *osiSolver = (OsiSolverInterface *) osi;

  return osiSolver->getRowSense()[row];
}

/** Generates cutting planes */
void CBC_LINKAGE Cbc_generateCuts( Cbc_Model *cbcModel, enum CutType ct, void *oc, int depth, int pass ) {
  assert(cbcModel && oc);

  /* Buffered rows and columns first, for exactly the reason Cbc_solve() opens
   * with this call (see the long note there): Cbc_addCol()/Cbc_addRow() only
   * append to the model->cXxx/rXxx staging arrays, so a model built entirely
   * through them presents solver_ as 0 x 0 until something flushes. Asking for
   * cuts on that is not merely useless, it is fatal -- CglGomory dies inside
   * CoinPackedMatrix::reverseOrderedCopyOf() reached via getMatrixByRow(), and
   * CglLandP dies as well. Of the 46 entry points in this file that touch the
   * solver, this was the only cut-facing one that did not flush. */
  Cbc_flush(cbcModel);

  OsiClpSolverInterface *solver = cbcModel->solver_;
  CglCutGenerator *cg = NULL;
  OsiCuts *osiCuts = (OsiCuts *) oc;
  int *int_param = cbcModel->int_param;

  /* A CUTTING PLANE IS SEPARATED FROM AN LP SOLUTION, and for most of the
   * generators below it is literally a row of the simplex tableau at the
   * current basis -- so there has to be one. All four of CBC's own C++ call
   * sites test for it (CbcModel.cpp:11239, :16960, :19045, :21714 each skip a
   * generator when needsOptimalBasis() && !solver_->basisIsAvailable()); this
   * function did not, which is why a caller who read an MPS file and asked for
   * cuts got a SIGSEGV instead of cuts.
   *
   * The mechanism is worth recording because the obvious guard does not catch
   * it: OsiClpSolverInterface::getWarmStart() is `return new
   * CoinWarmStartBasis(basis_);`, so it hands back a NON-NULL basis even for a
   * never-solved model -- one describing 0 structural and 0 artificial
   * variables. CglGomory.cpp:399 tests only `if (warmstart)`, passes, and then
   * indexes a zero-length status array.
   *
   * The predicate here is basisIsAvailable(), deliberately NOT
   * needsOptimalBasis(): a census over the mip-sanity corpus crashed 27 of 27
   * instances that had a proven optimum, always in the same four cells, and two
   * of those four -- CglTwomir and its Lagrangean variant -- report
   * needsOptimalBasis() == false and still die, in DGG_getData(). Skipping only
   * the generators that admit to needing a basis would have left those crashing.
   *
   * Solving rather than returning empty, also deliberately. Returning silently
   * with no cuts is the same shape of failure commit 609c9c48 introduced
   * elsewhere in this file: the caller cannot distinguish "this relaxation
   * yields no cuts" from "you forgot to solve". And it cannot make an answer
   * wrong -- a cut separated at the LP optimum of the formulation at depth 0 is
   * valid for the whole integer hull.
   *
   * The crash is not the only thing this fixes, and the second case is the more
   * insidious one. On cvrp_loose, changing one objective coefficient after
   * solving took CglGMI from 7 cuts to 0, CglRedSplit from 9 to 0 and
   * CglRedSplit2 from 31 to 0 -- silently, no crash. Since the only new code on
   * that path is the initialSolve() below, and it runs only when
   * basisIsAvailable() is false, an objective change must clear the stored basis;
   * those three generators then found nothing to separate and said so by
   * returning empty. A caller doing sensitivity analysis would have read that as
   * "no cuts exist here". */
  if (!solver->basisIsAvailable()) {
    solver->initialSolve();
    if (!solver->isProvenOptimal()) {
      /* No tableau to cut from, and no valid cut to be found: an infeasible
       * relaxation has an empty integer hull and an unbounded one has no
       * optimal basis. Empty is the right answer, and there is nothing the
       * caller could have done differently. */
      return;
    }
  }

  switch (ct) {
    case CT_Probing:
      {
        CglProbing *probingGen = new CglProbing();;
        cg = probingGen;

        // current defaults based on CbcSolver
        probingGen->setUsingObjective(1);
        probingGen->setMaxPass(1);
        probingGen->setMaxPassRoot(1);
        // Number of unsatisfied variables to look at
        probingGen->setMaxProbe(10);
        probingGen->setMaxProbeRoot(50);
        // How far to follow the consequences
        probingGen->setMaxLook(10);
        probingGen->setMaxLookRoot(50);
        probingGen->setMaxLookRoot(10);
        // Only look at rows with fewer than this number of elements
        probingGen->setMaxElements(200);
        probingGen->setMaxElementsRoot(300);
        probingGen->setRowCuts(-3);
      }
      break;
    case CT_Gomory:
      {
        CglGomory *cglGom = new CglGomory();
        cg = cglGom;
        cglGom->setLimitAtRoot(1000);
        cglGom->setLimit(50);
        break;
      }
    case CT_GMI:
      {
        cg = new CglGMI();
        break;
      }
    case CT_RedSplit:
      {
        cg = new CglRedSplit();
        break;
      }
    case CT_RedSplitG:
      {
        cg = new CglRedSplit2();
        break;
      }
    case CT_FlowCover:
      {
        cg = new CglFlowCover();
        break;
      }
    case CT_MIR:
      {
        CglMixedIntegerRounding2 *cgMIR = new CglMixedIntegerRounding2(1, true, 1);
        cg = cgMIR;
        cgMIR->setDoPreproc(1); // safer (and better)
        break;
      }
    case CT_TwoMIR:
      {
        CglTwomir *cgTwomir = new CglTwomir();
        cg = cgTwomir;
        cgTwomir->setMaxElements(250);
        break;
      }
    case CT_LaTwoMIR:
      {
        CglTwomir *cgTwomir = new CglTwomir();
        cg = cgTwomir;
        /* setTwomirType() ALONE DOES NOTHING. CglTwomir::generateCuts() opens
         * its Lagrangean block with
         *
         *   clpSolver = originalSolver_ ? getClpSolver(originalSolver_) : NULL;
         *   ...
         *   if (clpSolver) { useSolver = originalSolver_; assert(twomirType_); ...
         *
         * so with originalSolver_ still NULL -- passInOriginalSolver() is never
         * called here, unlike CbcSolverCutSetup.cpp:413 -- the entire block is
         * skipped and twomirType_ is never read. CT_LaTwoMIR is therefore an
         * alias for CT_TwoMIR through this entry point.
         *
         * Passing the solver in would not fix it, which is why this is left as
         * documentation rather than "corrected". The Lagrangean variants dualize
         * the rows that are NOT in the original formulation, and decide whether
         * to bother by comparing si.getNumRows() against
         * originalSolver_->getNumRows() (CglTwomir.cpp:137-138, CglGomory.cpp
         * :205-214). passInOriginalSolver() clones the solver at the moment of
         * the call, and this function builds a fresh generator per call from the
         * very solver it then separates on -- so the two row counts would be
         * equal by construction, the whenToDo==1 gate that type 12 selects would
         * never fire, and the caller would pay for a full solver clone per call
         * to reach the same cuts. There is no way for a C caller to say which of
         * its rows are cuts, which is the information the variant needs. */
        cgTwomir->setTwomirType(12);
        cgTwomir->setMaxElements(250);
        break;
      }

    case CT_LiftAndProject:
      cg = new CglLandP();
      break;
    case CT_ResidualCapacity:
      {
        CglResidualCapacity *cglRC = new CglResidualCapacity();
        cg = cglRC;
        cglRC->setDoPreproc(1);

        break;
      }
    case CT_ZeroHalf:
      cg = new CglZeroHalf();
      break;
    case CT_Clique:
      {
        char bkClique = 0;
        if (solver->getCGraph())
          bkClique = 1;
        if (int_param) {
          if (int_param[INT_PARAM_CGRAPH] == 2)
            bkClique = 1;
        }

        if (bkClique) {
          if (!solver->getCGraph()) {
            solver->checkCGraph();
          }
          cg = new CglBKClique();
        } else {
          CglClique *clqgen = new CglClique();
          clqgen->setStarCliqueReport(false);
          clqgen->setRowCliqueReport(false);
          clqgen->setMinViolation(1e-4);
          cg = clqgen;
        }
        break;
      }
    case CT_OddWheel:
      solver->checkCGraph();
      cg = new CglOddWheel();
      break;
    case CT_KnapsackCover:
      cg = new CglKnapsackCover();
      break;
  }

  CglTreeInfo treeInfo;
  treeInfo.level = depth;
  treeInfo.pass = pass;
  /* formulation_rows and inTree both default to -1 / false, and leaving them
   * there is not neutral. CglTwomir hands formulation_rows straight to
   * DGG_generateFormulationCuts(), which computes
   *
   *     num_rows = (data->nrow < nrows) ? data->nrow : nrows;
   *
   * i.e. min(nrow, -1) == -1, and then never enters its loop -- so CT_TwoMIR and
   * CT_LaTwoMIR silently produced no formulation cuts whatsoever through this
   * interface, with do_form_ enabled and no diagnostic anywhere. This interface
   * has no notion of which rows are cuts and which are original, so the row
   * count IS the formulation size.
   *
   * Measured rather than inferred, because the inference alone is not safe: on
   * cvrp_loose the count is 10 either way, which is exactly what you would see if
   * the reading were wrong. Calling CglTwomir twice on one solved LP with nothing
   * but this field changed (twomir-formrows-probe.cpp in the local harness) moves
   * the count on 8 of the 25 largest mip-sanity instances -- atlanta-ip 0 -> 46,
   * i.e. the generator's entire output through this interface was empty;
   * trdta5581 6460 -> 8300; supportcase12 62 -> 80; sp98ar 9 -> 16. The other 17
   * are unaffected, so an instance-level check can easily miss it.
   *
   * inTree has to be set in the same change rather than separately: both of
   * CglClique's uses of formulation_rows (CglClique.cpp:88-118) are gated on
   * info.inTree, so switching inTree on while formulation_rows was still -1
   * would newly feed the -1 to a generator that is correct today. */
  treeInfo.formulation_rows = solver->getNumRows();
  treeInfo.inTree = (depth > 0);

  if (cg != NULL) {
    cg->generateCuts(*solver, *osiCuts, treeInfo);
    delete cg;
  }
}

/** Creates a new cut pool and returns its pointer */
void * CBC_LINKAGE
OsiCuts_new() {
  OsiCuts *oc = new OsiCuts();
  return (void *) oc;
}

/** Deletes a cut pool */
void CBC_LINKAGE
OsiCuts_delete( void *osiCuts ) {
  OsiCuts *oc = (OsiCuts *) osiCuts;
  delete oc;
}

/** Returns the number of row cuts stored */
int CBC_LINKAGE
OsiCuts_sizeRowCuts( void *osiCuts ) {
  OsiCuts *oc = (OsiCuts *)osiCuts;
  return oc->sizeRowCuts();
}

/** Returns the number of row cuts stored */
int CBC_LINKAGE
OsiCuts_nzRowCut( void *osiCuts, int iRowCut ) {
  assert(iRowCut >= 0 && iRowCut < OsiCuts_sizeRowCuts(osiCuts) );
  OsiCuts *oc = (OsiCuts *)osiCuts;
  const OsiRowCut &rc = oc->rowCut(iRowCut);
  return rc.row().getNumElements();
}

/** Returns the variable indexes in a row cut */
const int * CBC_LINKAGE
OsiCuts_idxRowCut( void *osiCuts, int iRowCut ) {
  assert(iRowCut >= 0 && iRowCut < OsiCuts_sizeRowCuts(osiCuts) );
  OsiCuts *oc = (OsiCuts *)osiCuts;
  const OsiRowCut &rc = oc->rowCut(iRowCut);
  return rc.row().getIndices();
}

/** Returns the variable coefficients in a row cut */
const double * CBC_LINKAGE
OsiCuts_coefRowCut( void *osiCuts, int iRowCut ) {
  assert(iRowCut >= 0 && iRowCut < OsiCuts_sizeRowCuts(osiCuts) );
  OsiCuts *oc = (OsiCuts *)osiCuts;
  const OsiRowCut &rc = oc->rowCut(iRowCut);
  return rc.row().getElements();
}

/** Returns the variable coefficients in a row cut */
double CBC_LINKAGE
OsiCuts_rhsRowCut( void *osiCuts, int iRowCut ) {
  assert(iRowCut >= 0 && iRowCut < OsiCuts_sizeRowCuts(osiCuts) );
  OsiCuts *oc = (OsiCuts *)osiCuts;
  const OsiRowCut &rc = oc->rowCut(iRowCut);
  return rc.rhs();
}

/** Returns the sense of a row cut */
char CBC_LINKAGE
OsiCuts_senseRowCut( void *osiCuts, int iRowCut ) {
  assert(iRowCut >= 0 && iRowCut < OsiCuts_sizeRowCuts(osiCuts) );
  OsiCuts *oc = (OsiCuts *)osiCuts;
  const OsiRowCut &rc = oc->rowCut(iRowCut);
  return rc.sense();
}

void CBC_LINKAGE
OsiCuts_addRowCut( void *osiCuts, int nz, const int *idx, const double *coef, char sense, double rhs )
{
  sense = toupper(sense);
  OsiCuts *oc = (OsiCuts *) osiCuts;

  OsiRowCut orc;
  orc.setRow( nz, idx, coef );


  orc.setLb(-DBL_MAX);
  orc.setUb(DBL_MAX);

  switch (toupper(sense)) {
  case '=':
    orc.setLb(rhs);
    orc.setUb(rhs);
    break;
  case 'E':
    orc.setLb(rhs);
    orc.setUb(rhs);
    break;
  case '<':
    orc.setUb(rhs);
    break;
  case 'L':
    orc.setUb(rhs);
    break;
  case '>':
    orc.setLb(rhs);
    break;
  case 'G':
    orc.setLb(rhs);
    break;
  default:
    fprintf(stderr, "unknown row sense %c.", toupper(sense));
    abort();
  }

  oc->insert(orc);
}

/** adds a row cut (used in callback), stating that this is a globally valid cut */
void CBC_LINKAGE
OsiCuts_addGlobalRowCut( void *osiCuts, int nz, const int *idx, const double *coef, char sense, double rhs )
{
  sense = toupper(sense);
  OsiCuts *oc = (OsiCuts *) osiCuts;

  OsiRowCut orc;
  orc.setRow( nz, idx, coef );


  orc.setLb(-DBL_MAX);
  orc.setUb(DBL_MAX);

  switch (toupper(sense)) {
  case '=':
    orc.setLb(rhs);
    orc.setUb(rhs);
    break;
  case 'E':
    orc.setLb(rhs);
    orc.setUb(rhs);
    break;
  case '<':
    orc.setUb(rhs);
    break;
  case 'L':
    orc.setUb(rhs);
    break;
  case '>':
    orc.setLb(rhs);
    break;
  case 'G':
    orc.setLb(rhs);
    break;
  default:
    fprintf(stderr, "unknown row sense %c.", toupper(sense));
    abort();
  }

  orc.setGloballyValid(true);
  oc->insert(orc);
}


/** @brief Sets a variable to integer */
void CBC_LINKAGE
Osi_setInteger(void *osi, int index)
{
  OsiSolverInterface *osiSolver = (OsiSolverInterface *) osi;

  osiSolver->setInteger(index);
}

/** @brief Sets a variable to continuous */
void CBC_LINKAGE
Osi_setContinuous(void *osi, int index)
{
  OsiSolverInterface *osiSolver = (OsiSolverInterface *) osi;

  osiSolver->setContinuous(index);
}

int CBC_LINKAGE
Osi_getColNz(void *osi, int col)
{
  OsiSolverInterface *osiSolver = (OsiSolverInterface *) osi;
  const CoinPackedMatrix *cpmCol = osiSolver->getMatrixByCol();
  return cpmCol->getVectorLengths()[col];
}

/** @brief Indices of rows that a column appears
     *
     * @param model problem object
     * @param col column index
     * @return indices of rows that this column appears
     **/
const int *CBC_LINKAGE
Osi_getColIndices(void *osi, int col)
{
  OsiSolverInterface *osiSolver = (OsiSolverInterface *) osi;
  const CoinPackedMatrix *cpmCol = osiSolver->getMatrixByCol();
  const CoinBigIndex *starts = cpmCol->getVectorStarts();
  const int *cidx = cpmCol->getIndices() + starts[col];
  return cidx;
}

/** @brief Coefficients that a column appear in rows
     *
     * @param model problem object
     * @param col column index
     * @return coefficients of this column in rows
     **/
const double *CBC_LINKAGE
Osi_getColCoeffs(void *osi, int col)
{
  OsiSolverInterface *osiSolver = (OsiSolverInterface *) osi;

  const CoinPackedMatrix *cpmCol = osiSolver->getMatrixByCol();
  const CoinBigIndex *starts = cpmCol->getVectorStarts();
  const double *rcoef = cpmCol->getElements() + starts[col];
  return rcoef;
}

/** @brief Returns solution vector in OsiSolverInterface object */
const double * CBC_LINKAGE
Osi_getColSolution( void *osi )
{
  OsiSolverInterface *osiSolver = (OsiSolverInterface *) osi;

  return osiSolver->getColSolution();
}

/** Adds a new column */
void CBC_LINKAGE
Osi_addCol(void *osi, const char *name, double lb,
  double ub, double obj, char isInteger,
  int nz, int *rows, double *coefs)
{
  OsiSolverInterface *osiSolver = (OsiSolverInterface *) osi;

    osiSolver->addCol(nz, rows, coefs, lb, ub, obj, std::string(name));
    if (isInteger)
      osiSolver->setInteger(osiSolver->getNumCols() - 1);
}

/** @brief Returns vector of reduced costs */
const double * CBC_LINKAGE
Osi_getReducedCost( void *osi )
{
  OsiSolverInterface *osiSolver = (OsiSolverInterface *) osi;

  return osiSolver->getColSolution();
}

/** @brief Returns vector dual variables */
const double * CBC_LINKAGE
Osi_getRowPrice( void *osi )
{
  OsiSolverInterface *osiSolver = (OsiSolverInterface *) osi;

  return osiSolver->getRowPrice();
}

double CBC_LINKAGE
Osi_getObjValue( void *osi )
{
  OsiSolverInterface *osiSolver = (OsiSolverInterface *) osi;

  return osiSolver->getObjValue();
}

/** @brief Sets column upper bound */
void CBC_LINKAGE
Osi_setColUpper (void *osi, int elementIndex, double ub)
{
  OsiSolverInterface *osiSolver = (OsiSolverInterface *) osi;
  osiSolver->setColUpper(elementIndex, ub);
}

/** @brief Sets column upper bound */
void CBC_LINKAGE
Osi_setColLower(void *osi, int elementIndex, double lb)
{
  OsiSolverInterface *osiSolver = (OsiSolverInterface *) osi;
  osiSolver->setColLower(elementIndex, lb);
}

/** @brief integer tolerance */
double CBC_LINKAGE
Osi_getIntegerTolerance(void *osi)
{
  OsiSolverInterface *osiSolver = (OsiSolverInterface *) osi;
  return osiSolver->getIntegerTolerance();
}

double CBC_LINKAGE
Cbc_getAllowableGap(Cbc_Model* model)
{
  return model->dbl_param[DBL_PARAM_ALLOWABLE_GAP];
}

void CBC_LINKAGE
Cbc_setAllowableGap(Cbc_Model* model, double allowedGap)
{
  model->dbl_param[DBL_PARAM_ALLOWABLE_GAP] = allowedGap;
}

double CBC_LINKAGE
Cbc_getAllowableFractionGap(Cbc_Model* model)
{
  return model->dbl_param[DBL_PARAM_GAP_RATIO];
}

void CBC_LINKAGE
Cbc_setAllowableFractionGap(Cbc_Model* model, double allowedFracionGap)
{
  model->dbl_param[DBL_PARAM_GAP_RATIO] = allowedFracionGap;
}

/** returns the maximum number of nodes that can be explored in the search tree
 */
int CBC_LINKAGE
Cbc_getMaximumNodes(Cbc_Model *model)
{
  return model->int_param[INT_PARAM_MAX_NODES];
}

/** sets the maximum number of nodes that can be explored in the search tree
 */
void CBC_LINKAGE
Cbc_setMaximumNodes(Cbc_Model *model, int maxNodes)
{
  model->int_param[INT_PARAM_MAX_NODES] = maxNodes;
}

/** returns the maximum number of simplex iterations for LP solves
 */
int CBC_LINKAGE
Cbc_getMaximumIterations(Cbc_Model *model)
{
  return model->int_param[INT_PARAM_MAX_ITER];
}

/** sets the maximum number of simplex iterations for LP solves
 */
void CBC_LINKAGE
Cbc_setMaximumIterations(Cbc_Model *model, int maxIterations)
{
  model->int_param[INT_PARAM_MAX_ITER] = maxIterations;
}

/** returns solution limit for the search process
 */
int CBC_LINKAGE
Cbc_getMaximumSolutions(Cbc_Model *model)
{
  return model->int_param[INT_PARAM_MAX_SOLS];
}

/** sets a solution limit as a stopping criterion
 */
void CBC_LINKAGE
Cbc_setMaximumSolutions(Cbc_Model *model, int maxSolutions)
{
  model->int_param[INT_PARAM_MAX_SOLS] = maxSolutions;
}

/** returns the current log leven
 */
int CBC_LINKAGE
Cbc_getLogLevel(Cbc_Model *model)
{
  return model->int_param[INT_PARAM_LOG_LEVEL];
}

/** sets the log level
 */
void CBC_LINKAGE
Cbc_setLogLevel(Cbc_Model *model, int logLevel)
{
  model->int_param[INT_PARAM_LOG_LEVEL] = logLevel;
}

/** gets the tolerance for infeasibility in the LP solver
 */
double CBC_LINKAGE
Cbc_getPrimalTolerance(Cbc_Model *model)
{
  return model->dbl_param[DBL_PARAM_PRIMAL_TOL];
}

/** sets the tolerance for infeasibility in the LP solver
 */
void CBC_LINKAGE
Cbc_setPrimalTolerance(Cbc_Model *model, double tol)
{
  model->dbl_param[DBL_PARAM_PRIMAL_TOL] = tol;
}

/** gets the tolerance for optimality in the LP solver
 */
double CBC_LINKAGE
Cbc_getDualTolerance(Cbc_Model *model)
{
  return model->dbl_param[DBL_PARAM_DUAL_TOL];
}

/** sets the tolerance for optimality in the LP solver
 */
void CBC_LINKAGE
Cbc_setDualTolerance(Cbc_Model *model, double tol)
{
  model->dbl_param[DBL_PARAM_DUAL_TOL] = tol;
}

double CBC_LINKAGE
Cbc_getCutoff(Cbc_Model* model)
{
  return model->dbl_param[DBL_PARAM_CUTOFF];
}

void CBC_LINKAGE
Cbc_setCutoff(Cbc_Model* model, double cutoff)
{
  model->dbl_param[DBL_PARAM_CUTOFF] = cutoff;
}

void CBC_LINKAGE
Cbc_setLPmethod(Cbc_Model *model, enum LPMethod lpm ) {
  model->lp_method = lpm;
}

void CBC_LINKAGE
Cbc_setReoptMethod(Cbc_Model *model, enum ReoptMethod method)
{
  static const char *const keywords[] = { "auto", "dual", "primal", "barrier", "racing" };
  if (method < REOPT_Auto || method > REOPT_Racing) {
    fprintf(stderr, "Cbc_setReoptMethod: invalid method %d\n", static_cast< int >(method));
    abort();
  }
  Cbc_setParameter(model, "reoptMethod", keywords[method]);
}

/** gets the dual reductions to be used when solving the LP
 */
double CBC_LINKAGE
Cbc_getDualReductionsType(Cbc_Model *model){
  return model->red_type;
}

/** sets the dual reductions to be used when solving the LP
 */

void CBC_LINKAGE
Cbc_setDualReductionsType(Cbc_Model *model, enum LPReductions red) {
  model->red_type = red;
}


void * CBC_LINKAGE
Cbc_getSolverPtr(Cbc_Model *model) {
  return model->solver_;
}

void CBC_LINKAGE
Cbc_setDualPivot(Cbc_Model *model, enum DualPivot dp ) {
  model->dualp = dp;
}

double CBC_LINKAGE
Cbc_getMaximumSeconds(Cbc_Model *model)
{
  return model->dbl_param[DBL_PARAM_TIME_LIMIT];
}

void CBC_LINKAGE
Cbc_setMaximumSeconds(Cbc_Model *model, double maxSeconds)
{
  model->dbl_param[DBL_PARAM_TIME_LIMIT] = maxSeconds;
}

void CBC_LINKAGE
Cbc_storeNameIndexes(Cbc_Model *model, char _store)
{
  if (_store)
  {
    if (model->colNameIndex==NULL)
    {
      assert(model->rowNameIndex==NULL);
      model->colNameIndex = new NameIndex();
      model->rowNameIndex = new NameIndex();
    }
  }
  else
  {
    if (model->colNameIndex!=NULL)
    {
      NameIndex *m = (NameIndex *)model->colNameIndex;
      delete m;
      m = (NameIndex *)model->rowNameIndex;
      assert( m != NULL );
      delete m;

      model->colNameIndex = model->rowNameIndex = NULL;
    }
  }
}

int CBC_LINKAGE
Cbc_getColNameIndex(Cbc_Model *model, const char *name)
{
  if (!model->colNameIndex)
  {
    fprintf(stderr, "Call Cbc_storeNameIndex to enable name index search.");
    abort();
  }

  NameIndex &colNameIndex = *((NameIndex  *)model->colNameIndex);
  NameIndex::iterator it = colNameIndex.find(std::string(name));
  if (it == colNameIndex.end())
    return -1;

  return it->second;
}

int CBC_LINKAGE
Cbc_getRowNameIndex(Cbc_Model *model, const char *name)
{
  if (!model->rowNameIndex)
  {
    fprintf(stderr, "Call Cbc_storeNameIndex to enable name index search.");
    abort();
  }

  NameIndex &rowNameIndex = *((NameIndex  *)model->rowNameIndex);
  NameIndex::iterator it = rowNameIndex.find(std::string(name));
  if (it == rowNameIndex.end())
    return -1;

  return it->second;
}

static void *xmalloc( const size_t size )
{
   void *result = malloc( size );
   if (!result)
   {
      fprintf(stderr, "No more memory available. Trying to allocate %zu bytes.", size);
      abort();
   }

   return result;
}


static void *xrealloc( void *ptr, const size_t newSize ) {
  void *res = realloc( ptr, newSize );

  if (!res) {
      fprintf(stderr, "No more memory available. Trying to allocate %zu bytes.", newSize);
      abort();
   }

  return res;
}

void Cbc_addAllSOS( Cbc_Model *model, CbcModel &cbcModel ) {
  if (model->nSos == 0)
    return;

  std::vector< CbcObject *> objects;
  objects.reserve( model->nSos );
  for ( int i=0 ; i<model->nSos ; ++i ) {
    objects.push_back(
        new CbcSOS(
            &cbcModel,
            model->sosRowStart[i+1]-model->sosRowStart[i],
            model->sosEl + model->sosRowStart[i],
            model->sosElWeight + model->sosRowStart[i],
            (int)objects.size(),
            model->sosType[i]
          )
        ); // add in objects
  }

  cbcModel.addObjects( (int) objects.size(), objects.data() );

  for ( int i=0 ; i<model->nSos ; ++i )
    delete objects[i];
}

static void Cbc_addMS( Cbc_Model *model, CbcModel &cbcModel  ) {
  if ( model->nColsMS == 0 )
    return;

  cbcModel.setMIPStart( model->nColsMS, (const char **)model->colNamesMS, model->colValuesMS );
}

void Cbc_iniParams( Cbc_Model *model ) {
  model->lp_method = LPM_Auto;
  model->reopt_method = REOPT_Auto;
  model->reopt_pert_value = -1;
  model->reopt_presolve = -1;
  model->dualp = DP_Auto;
  model->cg_space = 0;
  model->cg_iv = NULL;
  model->cg_neighs = NULL;
  memset(model->int_param, 0, sizeof(model->int_param) );
  for ( int i=0 ; (i<N_DBL_PARAMS) ; ++i )
    model->dbl_param[i] = 0.0;

  model->int_param[INT_PARAM_PERT_VALUE]              =       50;
  model->int_param[INT_PARAM_IDIOT]                   =       -1;
  model->int_param[INT_PARAM_STRONG_BRANCHING]        =        5;
  model->int_param[INT_PARAM_CUT_DEPTH]               =       -1;
  model->int_param[INT_PARAM_MAX_NODES]               =  INT_MAX;
  /* Matches cbc's own "trust" (numberBeforeTrust) default of 10
   * (CbcParameters::setDefaultValues), which this used to diverge from at
   * 5 with no measured benefit -- keep the two in sync unless a real
   * benchmark justifies a different C-API-only default again. */
  model->int_param[INT_PARAM_NUMBER_BEFORE]           =       10;
  model->int_param[INT_PARAM_FPUMP_ITS]               =       30;
  model->int_param[INT_PARAM_MAX_SOLS]                =  INT_MAX;
  model->int_param[INT_PARAM_CUT_PASS]                =       -1;
  model->int_param[INT_PARAM_CUT_PASS_IN_TREE]        =        1;
  model->int_param[INT_PARAM_LOG_LEVEL]               =        1;
  model->int_param[INT_PARAM_MAX_SAVED_SOLS]          =       10;
  model->int_param[INT_PARAM_MULTIPLE_ROOTS]          =        0;
  model->int_param[INT_PARAM_THREADS]                 =       -1;
  model->int_param[INT_PARAM_ROUND_INT_VARS]          =        1;
  model->int_param[INT_PARAM_RANDOM_SEED]             =        1;
  model->int_param[INT_PARAM_ELAPSED_TIME]            =        1;
  model->int_param[INT_PARAM_CGRAPH]                  =        1;
  model->int_param[INT_PARAM_CLIQUE_MERGING]          =       -1; // not set
  model->int_param[INT_PARAM_MAX_NODES_NOT_IMPROV_FS] =  INT_MAX;
  model->int_param[INT_PARAM_MAX_ITER]                =  INT_MAX;
  model->int_param[INT_PARAM_MIPSTART_FIX]            =        0;

  model->dbl_param[DBL_PARAM_PRIMAL_TOL]             =          1e-6;
  model->dbl_param[DBL_PARAM_DUAL_TOL]               =          1e-6;
  model->dbl_param[DBL_PARAM_ZERO_TOL]               =         1e-20;
  model->dbl_param[DBL_PARAM_INT_TOL]                =          1e-6;
  model->dbl_param[DBL_PARAM_PRESOLVE_TOL]           =          1e-8;
  model->dbl_param[DBL_PARAM_TIME_LIMIT]             =  COIN_DBL_MAX;
  model->dbl_param[DBL_PARAM_PSI]                    =          -1.0;
  model->dbl_param[DBL_PARAM_CUTOFF]                 =  COIN_DBL_MAX;
  model->dbl_param[DBL_PARAM_ALLOWABLE_GAP]          =         1e-10;
  model->dbl_param[DBL_PARAM_GAP_RATIO]              =        0.0001;
  model->dbl_param[DBL_PARAM_MAX_SECS_NOT_IMPROV_FS] =  COIN_DBL_MAX;
}

void CBC_LINKAGE Cbc_getBuildInfo(char *str) {
  sprintf(str, "Cbc version: %s\n", CBC_VERSION);
  char s[128];
  sprintf(s, "Build date: %s\n", __DATE__);
  strcat(str, s);
  strcat(str, "Build type: ");
#ifdef NDEBUG
  strcat(str, "Release\n");
#else
  strcat(str, "Debug\n");
#endif

#ifdef __GNUC__
  sprintf(s, "Built with G++ version %s\n", __VERSION__);
  strcat(str, s);
#endif
  strcat(str, "Components:\n");
#ifdef CBC_HAS_NAUTY
  strcat(str, "  nauty: yes\n");
#else
  strcat(str, "  nauty: no\n");
#endif
#ifdef CBC_THREAD
  strcat(str, "  threads: yes\n");
#else
  strcat(str, "  threads: no\n");
#endif
  strcat(str, "  compression formats:");
  if (Cbc_supportsGzip())
    strcat(str, " gz");
  if (Cbc_supportsBzip2())
    strcat(str, " bz2");

  strcat(str, "\n");
}

#if defined(__MWERKS__)
#pragma export off
#endif

/* vi: softtabstop=2 shiftwidth=2 expandtab tabstop=2
*/
